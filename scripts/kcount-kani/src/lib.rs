//! Standalone offline formal verification harness for pure `grm kcount`
//! bit-level and checked-header-decoding kernels synchronized with
//! `feat/kcount-3-archive-preflight` (`3a1f72fd`, stacked on `main` `91b18b2e`).
//!
//! Zero external crate dependencies and zero edits to the repository root's
//! `Cargo.toml`, `Cargo.lock`, or `src/`.

pub mod header_kernel;
pub mod key_kernel;

#[cfg(kani)]
mod kani_proofs;

/// Unit tests using synthetic / made-up inputs and golden mixer vectors.
#[cfg(test)]
mod tests {
    use crate::header_kernel::*;
    use crate::key_kernel::*;

    fn pack_acgt_u128(seq: &str) -> u128 {
        seq.bytes().fold(0u128, |acc, b| {
            let c = match b {
                b'A' => 0u128,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => panic!("unexpected synthetic base"),
            };
            (acc << 2) | c
        })
    }

    /// Exact algebraic proof of mixer bijectivity across EVERY `k = 5..=64`.
    ///
    /// Combined with the Kani CBMC symbolic proofs of `undo_xorshift_u64` and
    /// `undo_xorshift_u128` over the full `2^64` / `2^128` bitvector domains:
    ///
    /// - Each xorshift step `f_s(x) = x ^ (x >> s)` on `[0, 2^(2k) - 1]` with
    ///   `1 <= s < 2k` is proven bijective with exact inverse `undo_xorshift`
    ///   by Kani CBMC.
    /// - Each modular multiplication step `g_m(x) = (x * m) mod 2^(2k)` is a
    ///   ring automorphism of `Z / 2^(2k) Z` iff `(m * m_inv) mod 2^(2k) == 1`.
    ///   By associativity of multiplication in `Z / 2^(2k) Z`,
    ///   `((x * m) * m_inv) mod 2^(2k) == (x * (m * m_inv)) mod 2^(2k) == x`
    ///   and `((y * m_inv) * m) mod 2^(2k) == y` for ALL `x, y in [0, 2^(2k) - 1]`.
    ///
    /// Therefore `unmix(mix(x)) == x` and `mix(unmix(x)) == x` hold universally
    /// across all `2^(2k)` values for every `k in 5..=64`, without bit-blasting
    /// 64-bit or 128-bit multiplication in CBMC.
    #[test]
    fn exact_algebraic_mixer_bijectivity_all_k_5_to_64() {
        for k in MIN_K..=MAX_K_U64 {
            let s64 = KmerSpace64::new(k);
            let s128 = KmerSpace128::new(k);
            let bits = 2 * k as u32;
            let mask = s64.mask();
            assert_eq!(s64.bits(), bits);
            assert_eq!(s128.bits(), bits);
            assert_eq!(s128.mask(), mask as u128);

            for &sample in &[0u64, 1, mask, 0xdead_beef_cafe_babe & mask] {
                let rc_key = reverse_complement_u64(sample, k);
                let rc_dna = dna_reverse_complement_u64(sample, k);
                let rc_slow = reverse_complement_u64_slow(sample, k);
                assert_eq!(rc_key, rc_slow);
                assert_eq!(rc_dna, rc_slow);
            }

            for &sh in s64.shifts() {
                assert!(sh >= 1 && sh < bits, "k={k}: invalid u64 shift {sh}");
            }
            for i in 0..2 {
                let m = s64.mul()[i];
                let inv = s64.mul_inv()[i];
                assert_eq!(m & 1, 1, "k={k} mul[{i}] must be odd");
                assert!(m <= mask, "k={k} mul[{i}] escaped mask");
                assert!(inv <= mask, "k={k} mul_inv[{i}] escaped mask");
                assert_eq!(
                    m.wrapping_mul(inv) & mask,
                    1,
                    "k={k} mul[{i}] * mul_inv[{i}] != 1 (mod 2^{bits})"
                );
                assert_eq!(
                    inv.wrapping_mul(m) & mask,
                    1,
                    "k={k} mul_inv[{i}] * mul[{i}] != 1 (mod 2^{bits})"
                );
            }
        }

        for k in (MAX_K_U64 + 1)..=MAX_K {
            let s128 = KmerSpace128::new(k);
            let bits = 2 * k as u32;
            let mask = s128.mask();
            assert_eq!(s128.bits(), bits);
            let want_mask = if bits == 128 {
                u128::MAX
            } else {
                (1u128 << bits) - 1
            };
            assert_eq!(mask, want_mask);

            for &sh in s128.shifts() {
                assert!(sh >= 1 && sh < bits, "k={k}: invalid u128 shift {sh}");
            }
            for i in 0..3 {
                let m = s128.mul()[i];
                let inv = s128.mul_inv()[i];
                assert_eq!(m & 1, 1, "k={k} mul[{i}] must be odd");
                assert!(m <= mask, "k={k} mul[{i}] escaped mask");
                assert!(inv <= mask, "k={k} mul_inv[{i}] escaped mask");
                assert_eq!(
                    m.wrapping_mul(inv) & mask,
                    1,
                    "k={k} mul[{i}] * mul_inv[{i}] != 1 (mod 2^{bits})"
                );
                assert_eq!(
                    inv.wrapping_mul(m) & mask,
                    1,
                    "k={k} mul_inv[{i}] * mul[{i}] != 1 (mod 2^{bits})"
                );
            }
        }
    }

    /// Pins all 24 golden `(k, x, mix(x))` vectors from `src/kcount/key.rs`
    /// (`u128_golden_mix_unmix_vectors_for_k33_45_61_64`) to guarantee exact
    /// bit-for-bit parity of the standalone kernel with upstream `src/kcount/key.rs`.
    #[test]
    fn golden_vectors_match_upstream_key_rs() {
        let vectors: &[(usize, u128, u128)] = &[
            // k = 33
            (33, 0, 0),
            (33, 1, 0x0000_0000_0000_0002_c6bd_83ad_7ea0_0ebd),
            (
                33,
                0x0000_0000_0000_0003_ffff_ffff_ffff_ffff,
                0x0000_0000_0000_0003_dca9_93c1_2f6c_9514,
            ),
            (33, 1u128 << 64, 0x0000_0000_0000_0002_a20c_7343_d591_b2ad),
            (
                33,
                (1u128 << 64) - 1,
                0x0000_0000_0000_0000_9d81_f873_9446_2c38,
            ),
            (
                33,
                0x0000_0000_0000_0003_fedc_ba98_7654_3210,
                0x0000_0000_0000_0001_49cb_45b7_f531_cbc6,
            ),
            // k = 45
            (45, 0, 0),
            (45, 1, 0x0000_0000_0250_c429_0854_2abe_8ff7_c921),
            (
                45,
                0x0000_0000_03ff_ffff_ffff_ffff_ffff_ffff,
                0x0000_0000_00b3_b096_c07c_333b_b423_f3d8,
            ),
            (45, 1u128 << 64, 0x0000_0000_0189_d23e_fba5_123c_66bd_7f76),
            (
                45,
                (1u128 << 64) - 1,
                0x0000_0000_0362_f343_c680_a589_d382_cd57,
            ),
            (
                45,
                0x0000_0000_01ab_cdef_fedc_ba98_7654_3210,
                0x0000_0000_03e5_4841_e543_016e_bc37_202b,
            ),
            // k = 61
            (61, 0, 0),
            (61, 1, 0x023e_c830_ade2_519d_0b46_8de6_0294_a4b9),
            (
                61,
                0x03ff_ffff_ffff_ffff_ffff_ffff_ffff_ffff,
                0x01d8_108a_1031_c0f9_e432_b02c_204f_b00f,
            ),
            (61, 1u128 << 64, 0x007b_080b_e46f_be7e_dc2c_95d3_b5d2_795f),
            (
                61,
                (1u128 << 64) - 1,
                0x02f0_ba31_e0a5_6ea9_1e13_356d_29bb_2061,
            ),
            (
                61,
                0x0123_4567_89ab_cdef_fedc_ba98_7654_3210,
                0x0347_a06a_fdaf_8764_194e_0aac_0d4e_f7b3,
            ),
            // k = 64
            (64, 0, 0),
            (64, 1, 0xdbc7_bf54_1232_993a_4b7d_2a48_04f5_8550),
            (64, u128::MAX, 0x5ff0_7f61_29d4_0d54_fd70_ae30_9ab7_162a),
            (64, 1u128 << 64, 0x9cbf_a7d3_433e_c957_fe92_457d_8521_eebd),
            (
                64,
                (1u128 << 64) - 1,
                0xd8af_c574_455f_ea5d_af43_82c2_0b05_80b7,
            ),
            (
                64,
                0x0123_4567_89ab_cdef_fedc_ba98_7654_3210,
                0xbe0e_2d6d_301d_2d17_99aa_e2cc_f6d5_cc1e,
            ),
        ];
        for &(k, x, want_y) in vectors {
            let space = KmerSpace128::new(k);
            assert_eq!(space.mix(x), want_y, "mix mismatch at k={k}");
            assert_eq!(space.unmix(want_y), x, "unmix mismatch at k={k}");
        }
    }

    #[test]
    fn boundary_checks_for_headers_rle_spss_and_finalize_count() {
        assert_eq!(finalize_u32_count(0, false), Ok((0, false)));
        assert_eq!(
            finalize_u32_count(u32::MAX as u64, false),
            Ok((u32::MAX, false))
        );
        assert!(finalize_u32_count(u32::MAX as u64 + 1, false).is_err());
        assert_eq!(
            finalize_u32_count(u32::MAX as u64 + 1, true),
            Ok((u32::MAX, true))
        );
        assert_eq!(finalize_u32_count(u64::MAX, true), Ok((u32::MAX, true)));

        // Empty .spss header + layout round-trip check.
        let mut spss_head = [0u8; SPSS_HEADER_LEN];
        spss_head[0..8].copy_from_slice(MAGIC_SPSS1);
        spss_head[8] = 31;
        spss_head[9] = InputModality::Assembly as u8;
        let p1 = parse_spss_header_phase1(&spss_head, 88).expect("valid empty spss");
        let l_len = 0u64.to_le_bytes();
        let layout = parse_spss_layout_phase2(&p1, 88, &l_len).expect("valid empty layout");
        assert_eq!(layout.lengths_byte_len, 0);
        assert_eq!(layout.packed_len, 0);
        assert_eq!(
            spss_trailing_padding_mask(p1.total_bases, layout.packed_off, layout.packed_len),
            None
        );

        // .prof.bin header with modality, saturation flag, and saturated_counts <= counts_at_cap.
        let mut prof_head = [0u8; PROF_HEADER_LEN];
        prof_head[0..8].copy_from_slice(MAGIC_PROF1);
        prof_head[8] = 31;
        prof_head[9] = InputModality::Reads as u8;
        prof_head[10] = FLAG_PROF_SATURATED_COUNTS;
        prof_head[12..16].copy_from_slice(&MAX_COUNT.to_le_bytes());
        prof_head[16..24].copy_from_slice(&1u64.to_le_bytes());
        prof_head[24..32].copy_from_slice(&100u64.to_le_bytes());
        prof_head[32..40].copy_from_slice(&2u64.to_le_bytes());
        let ph = parse_profile_header(&prof_head, PROF_HEADER_LEN as u64 + PROF_MIN_RECORD_BYTES)
            .expect("valid profile header");
        assert_eq!(ph.modality, InputModality::Reads);
        assert!(ph.saturated_flag);
        assert_eq!(ph.saturated_counts, 2);
        assert_eq!(
            validate_profile_decoded_counts_meta(&ph, 0, 100, MAX_COUNT, 1),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_profile_decoded_counts_meta(&ph, 0, 100, MAX_COUNT, 2),
            Ok(())
        );

        // Worst-case .prof.bin RLE entry (run = 256 takes 3 bytes -> 256 <= 3 * 86 = 258).
        let (buf, len) = encode_profile_run_entry(0, 0, MAX_PROFILE_RUN).expect("valid max run");
        assert_eq!(len, 3);
        assert!(MAX_PROFILE_RUN <= (len as u64) * MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE);
        let mut pos = 0usize;
        let (val, run, new_len) =
            decode_profile_run_step(&buf[..len], &mut pos, 0, 0, MAX_PROFILE_RUN as usize)
                .expect("decode max run");
        assert_eq!((val, run, new_len, pos), (0, MAX_PROFILE_RUN, 256, 3));

        // PackedBaseStream sequential refill & base extraction check.
        let mut stream = PackedBaseStreamState::new(100, 10);
        let acc = stream
            .step_base_at(1, 0b11_10_01_00, 0x00)
            .expect("sequential first refill");
        assert_eq!(acc.refill, Some((100, 10)));
        assert_eq!(acc.buf_index, 0);
        assert_eq!(acc.bit_shift, 2);
        assert_eq!(acc.base_code, 1);
        assert_eq!(acc.remaining_after, 0);
        assert_eq!(stream.finish(40), Ok(()));
    }

    #[test]
    fn ktab_min_count_and_decoded_summary_bounds() {
        let table_len = (2 * (BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
        let min_file_len = KTAB_HEADER_LEN as u64 + table_len;

        let make_ktab_head =
            |k: u8, key_width: u8, flags: u8, min_c: u32, max_c: u32, n_kmers: u64, sat: u64| {
                let mut head = [0u8; KTAB_HEADER_LEN];
                head[0..8].copy_from_slice(MAGIC_KTAB);
                head[8] = k;
                head[9] = BUCKET_BITS as u8;
                head[10] = key_width;
                head[11] = flags;
                head[12] = InputModality::Reads as u8;
                head[16..20].copy_from_slice(&min_c.to_le_bytes());
                head[20..24].copy_from_slice(&max_c.to_le_bytes());
                head[24..32].copy_from_slice(&n_kmers.to_le_bytes());
                head[32..40].copy_from_slice(&sat.to_le_bytes());
                head
            };

        // Non-empty .ktab rejects min_count > max_count_observed.
        let bad_min = make_ktab_head(31, 8, 0, 5, 4, 10, 0);
        assert_eq!(
            parse_ktab_header(&bad_min, min_file_len),
            Err(HeaderError::InconsistentMetadata)
        );

        // Empty .ktab permits min_count = 1 with max_count_observed = 0.
        let empty_ok = make_ktab_head(31, 8, FLAG_PRESENCE_ONLY, 1, 0, 0, 0);
        let eh = parse_ktab_header(&empty_ok, min_file_len).expect("valid empty ktab");
        assert_eq!(validate_ktab_decoded_counts_meta(&eh, 0, 0, 0), Ok(()));

        // Exact key_width check: rejects 16 for k <= 32 and 8 for k > 32.
        let wide_for_31 = make_ktab_head(31, 16, 0, 1, 4, 10, 0);
        assert_eq!(
            parse_ktab_header(&wide_for_31, min_file_len),
            Err(HeaderError::KeyWidthMismatch)
        );
        let narrow_for_33 = make_ktab_head(33, 8, 0, 1, 4, 10, 0);
        assert_eq!(
            parse_ktab_header(&narrow_for_33, min_file_len),
            Err(HeaderError::KeyWidthMismatch)
        );

        // Decoded summary checks enforce min_count <= observed_min <= observed_max.
        let valid_head = make_ktab_head(31, 8, 0, 3, 12, 10, 0);
        let kh = parse_ktab_header(&valid_head, min_file_len).expect("valid ktab header");
        assert_eq!(
            validate_ktab_decoded_counts_meta(&kh, 2, 12, 0),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_ktab_decoded_counts_meta(&kh, 13, 12, 0),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(validate_ktab_decoded_counts_meta(&kh, 3, 12, 0), Ok(()));
        assert_eq!(validate_ktab_decoded_counts_meta(&kh, 12, 12, 0), Ok(()));
    }

    #[test]
    fn spss_write_key_width_range_and_even_k_palindromes() {
        // Exact width enforcement (width_bytes == want_width).
        for k in [5usize, 31, 32] {
            assert_eq!(validate_spss_write_key_width(k, 8), Ok(8));
            assert_eq!(
                validate_spss_write_key_width(k, 16),
                Err(HeaderError::KeyWidthMismatch)
            );
        }
        for k in [33usize, 45, 64] {
            assert_eq!(validate_spss_write_key_width(k, 16), Ok(16));
            assert_eq!(
                validate_spss_write_key_width(k, 8),
                Err(HeaderError::KeyWidthMismatch)
            );
        }

        // Even-k palindromes (raw == rc) must be accepted (`x <= rc`, not `x < rc`).
        let pal_6 = pack_acgt_u128("AACGTT");
        let s6 = KmerSpace64::new(6);
        assert_eq!(s6.reverse_complement(pal_6 as u64) as u128, pal_6);
        let mixed_6 = s6.mix(pal_6 as u64) as u128;
        assert_eq!(s6.unmix(mixed_6 as u64) as u128, pal_6);
        assert_eq!(validate_spss_write_key(6, 8, mixed_6, pal_6), Ok(()));
        assert_eq!(
            validate_spss_write_key(6, 16, mixed_6, pal_6),
            Err(HeaderError::KeyWidthMismatch)
        );

        let pal_32 = pack_acgt_u128(&"ACGT".repeat(8));
        let s32 = KmerSpace64::new(32);
        assert_eq!(s32.reverse_complement(pal_32 as u64) as u128, pal_32);
        let mixed_32 = s32.mix(pal_32 as u64) as u128;
        assert_eq!(validate_spss_write_key(32, 8, mixed_32, pal_32), Ok(()));

        let pal_34_seq = format!("A{}T", "ACGT".repeat(8));
        let pal_34 = pack_acgt_u128(&pal_34_seq);
        let s34 = KmerSpace128::new(34);
        assert_eq!(s34.reverse_complement(pal_34), pal_34);
        let mixed_34 = s34.mix(pal_34);
        assert_eq!(s34.unmix(mixed_34), pal_34);
        assert_eq!(validate_spss_write_key(34, 16, mixed_34, pal_34), Ok(()));
        assert_eq!(
            validate_spss_write_key(34, 8, mixed_34, pal_34),
            Err(HeaderError::KeyWidthMismatch)
        );

        let pal_64 = pack_acgt_u128(&"ACGT".repeat(16));
        let s64 = KmerSpace128::new(64);
        assert_eq!(s64.reverse_complement(pal_64), pal_64);
        let mixed_64 = s64.mix(pal_64);
        assert_eq!(validate_spss_write_key(64, 16, mixed_64, pal_64), Ok(()));

        // Non-canonical key (raw > rc) must be rejected.
        let non_canon_6 = pack_acgt_u128("TTTTTT");
        assert!(non_canon_6 > s6.reverse_complement(non_canon_6 as u64) as u128);
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, non_canon_6),
            Err(HeaderError::InconsistentMetadata)
        );

        // Out-of-range keys (>= 4^k) must be rejected.
        for k in [5usize, 31, 33, 61] {
            let width = if k <= MAX_K_U64 { 8 } else { 16 };
            let too_big = 1u128 << (2 * k);
            assert_eq!(
                validate_spss_write_key(k, width, too_big, 0),
                Err(HeaderError::OutOfRange)
            );
            assert_eq!(
                validate_spss_write_key(k, width, 0, too_big),
                Err(HeaderError::OutOfRange)
            );
        }
    }

    #[test]
    fn spss_packed_base_stream_sequential_refill_padding_and_digest_slot() {
        let packed_off = (SPSS_HEADER_LEN as u64) + 16;
        let packed_len = SPSS_STREAM_BUF_LEN + 3;
        // 2 valid bases in the final byte -> valid_mask = 0x0f, padding bits = 0xf0.
        let total_bases = ((packed_len - 1) as u64) * 4 + 2;

        // 1. Out-of-order skip-ahead from byte 0 to byte 1 is rejected.
        let mut skip_stream = PackedBaseStreamState::new(packed_off, packed_len);
        assert_eq!(
            skip_stream.step_base_at(4, 0, 0),
            Err(HeaderError::InconsistentMetadata)
        );

        // 2. Multi-chunk sequential refill retains the exact final hashed byte.
        let mut stream = PackedBaseStreamState::new(packed_off, packed_len);
        let first = stream
            .step_base_at(0, 0b00_00_00_10, 0xff)
            .expect("first 64 KiB refill");
        assert_eq!(first.refill, Some((packed_off, SPSS_STREAM_BUF_LEN)));
        assert_eq!(first.buf_index, 0);
        assert_eq!(first.base_code, 2);
        assert_eq!(first.remaining_after, 3);
        assert_eq!(stream.last_byte, None);
        assert_eq!(
            stream.finish(total_bases),
            Err(HeaderError::InconsistentMetadata)
        );

        // Second chunk refill covers the final 3 bytes and captures last_byte.
        let second = stream
            .step_base_at(SPSS_STREAM_BUF_LEN * 4, 0b00_00_11_01, 0x0b)
            .expect("final 3-byte refill");
        assert_eq!(
            second.refill,
            Some((packed_off + SPSS_STREAM_BUF_LEN as u64, 3))
        );
        assert_eq!(second.buf_index, 0);
        assert_eq!(second.base_code, 1);
        assert_eq!(second.remaining_after, 0);
        assert_eq!(stream.last_byte, Some(0x0b));

        // Rewind past active 64 KiB window is rejected.
        assert_eq!(
            stream.step_base_at(0, 0, 0),
            Err(HeaderError::InconsistentMetadata)
        );
        // Past-end base index is rejected.
        assert_eq!(
            stream.step_base_at(packed_len * 4, 0, 0),
            Err(HeaderError::OutOfRange)
        );
        // Trailing padding bits are zero on 0x0b -> finish succeeds.
        assert_eq!(stream.finish(total_bases), Ok(()));

        // Non-zero trailing padding bit (0x1b & !0x0f != 0) is rejected.
        let mut bad_pad = PackedBaseStreamState::new(packed_off, 1);
        let acc = bad_pad
            .step_base_at(0, 0x00, 0x1b)
            .expect("single-byte refill");
        assert_eq!(acc.base_code, 3);
        assert_eq!(bad_pad.last_byte, Some(0x1b));
        assert_eq!(bad_pad.finish(2), Err(HeaderError::NonZeroReserved));

        // Digest slot [48..80] bounds and equality check mirror.
        let file_len = packed_off + packed_len as u64;
        let expected_digest = [0x42u8; 32];
        let mut mutated_digest = expected_digest;
        mutated_digest[31] ^= 0x01;
        assert_eq!(
            validate_spss_digest_slot_and_len(
                file_len,
                file_len,
                &expected_digest,
                &expected_digest
            ),
            Ok((48, 80))
        );
        assert_eq!(
            validate_spss_digest_slot_and_len(
                file_len,
                file_len + 1,
                &expected_digest,
                &expected_digest
            ),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_digest_slot_and_len(79, 79, &expected_digest, &expected_digest),
            Err(HeaderError::Truncated)
        );
        assert_eq!(
            validate_spss_digest_slot_and_len(
                file_len,
                file_len,
                &expected_digest,
                &mutated_digest
            ),
            Err(HeaderError::InconsistentMetadata)
        );
    }

    /// Documents the precondition asymmetry on dirty high bits above `2k`:
    /// `KmerSpace64::mix`/`unmix` (delegating to `dna::KmerSpace`) expect
    /// `x <= mask(k)` and do not mask dirty high bits on entry, whereas
    /// `KmerSpace128` (`k >= 33`) masks `x &= self.mask` / `y &= self.mask`
    /// on entry.
    #[test]
    fn high_bit_masking_asymmetry_between_u64_and_u128() {
        let s31 = KmerSpace64::new(31);
        let dirty_u64 = 1u64 << 63; // bit above 2*31 = 62
        assert_ne!(s31.mix(dirty_u64), s31.mix(dirty_u64 & s31.mask()));
        assert_ne!(s31.unmix(dirty_u64), s31.unmix(dirty_u64 & s31.mask()));
        assert!(s31.mix(dirty_u64) <= s31.mask());
        assert!(s31.unmix(dirty_u64) <= s31.mask());

        let s33 = KmerSpace128::new(33);
        let dirty_u128 = 1u128 << 127; // bit above 2*33 = 66
        assert_eq!(s33.mix(dirty_u128), s33.mix(dirty_u128 & s33.mask()));
        assert_eq!(s33.unmix(dirty_u128), s33.unmix(dirty_u128 & s33.mask()));
    }
}
