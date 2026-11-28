//! Standalone offline formal verification harness for pure `grm kcount`
//! bit-level and checked-header-decoding kernels.
//!
//! Zero external crate dependencies and zero edits to the repository root's
//! `Cargo.toml`, `Cargo.lock`, or `src/`.

pub mod header_kernel;
pub mod key_kernel;

#[cfg(kani)]
mod kani_proofs;

#[cfg(test)]
mod tests {
    use crate::header_kernel::*;
    use crate::key_kernel::*;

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

        // PackedBaseStream refill & base extraction check.
        let mut stream = PackedBaseStreamState::new(100, 10);
        let acc = stream.step_base_at(5, 0b11_10_01_00);
        assert_eq!(acc.refill, Some((101, 9)));
        assert_eq!(acc.buf_index, 0);
        assert_eq!(acc.bit_shift, 2);
        assert_eq!(acc.base_code, 1);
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
