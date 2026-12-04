//! Standalone formal verification harness for pure `grm kcount`
//! bit-level and checked-header-decoding kernels synchronized with
//! `main` (`b69b11dd`).
//!
//! Zero external crate dependencies and zero edits to the repository root's
//! `Cargo.toml`, `Cargo.lock`, `src/`, `tests/`, or `docs/`.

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

    /// Pins 84 golden `(k, x, mix(x))` vectors checking every `k = 5..=32`
    /// (generated from live `src/dna.rs` `dna::KmerSpace::new(k).mix(x)`) and
    /// 24 golden vectors checking `k = 33, 45, 61, 64` (from `src/kcount/key.rs`
    /// `u128_golden_mix_unmix_vectors_for_k33_45_61_64`). The other 28 values
    /// in `k = 33..=64` are not pinned as golden vectors; they are covered by
    /// `exact_algebraic_mixer_bijectivity_all_k_5_to_64` and the Kani proofs.
    #[test]
    fn golden_vectors_match_upstream_key_rs() {
        let u64_vectors: &[(usize, u64, u64)] = &[
            (5, 0x0000_0000_0000_0001, 0x0000_0000_0000_01ad),
            (5, 0x0000_0000_0000_03ff, 0x0000_0000_0000_00fb),
            (5, 0x0000_0000_0000_02be, 0x0000_0000_0000_00e3),
            (6, 0x0000_0000_0000_0001, 0x0000_0000_0000_02ca),
            (6, 0x0000_0000_0000_0fff, 0x0000_0000_0000_0c55),
            (6, 0x0000_0000_0000_0abe, 0x0000_0000_0000_0d7f),
            (7, 0x0000_0000_0000_0001, 0x0000_0000_0000_2743),
            (7, 0x0000_0000_0000_3fff, 0x0000_0000_0000_1809),
            (7, 0x0000_0000_0000_3abe, 0x0000_0000_0000_2d3d),
            (8, 0x0000_0000_0000_0001, 0x0000_0000_0000_6cfd),
            (8, 0x0000_0000_0000_ffff, 0x0000_0000_0000_6fb6),
            (8, 0x0000_0000_0000_babe, 0x0000_0000_0000_b707),
            (9, 0x0000_0000_0000_0001, 0x0000_0000_0003_45e0),
            (9, 0x0000_0000_0003_ffff, 0x0000_0000_0000_751d),
            (9, 0x0000_0000_0002_babe, 0x0000_0000_0003_0595),
            (10, 0x0000_0000_0000_0001, 0x0000_0000_000d_fd89),
            (10, 0x0000_0000_000f_ffff, 0x0000_0000_0001_29fc),
            (10, 0x0000_0000_000e_babe, 0x0000_0000_0004_dfef),
            (11, 0x0000_0000_0000_0001, 0x0000_0000_003e_fde5),
            (11, 0x0000_0000_003f_ffff, 0x0000_0000_0023_e990),
            (11, 0x0000_0000_003e_babe, 0x0000_0000_0039_af44),
            (12, 0x0000_0000_0000_0001, 0x0000_0000_003a_eedd),
            (12, 0x0000_0000_00ff_ffff, 0x0000_0000_00c4_09ea),
            (12, 0x0000_0000_00fe_babe, 0x0000_0000_00c0_b241),
            (13, 0x0000_0000_0000_0001, 0x0000_0000_013a_fa2e),
            (13, 0x0000_0000_03ff_ffff, 0x0000_0000_0092_abfa),
            (13, 0x0000_0000_02fe_babe, 0x0000_0000_030e_713f),
            (14, 0x0000_0000_0000_0001, 0x0000_0000_02c6_bfc2),
            (14, 0x0000_0000_0fff_ffff, 0x0000_0000_0c32_8347),
            (14, 0x0000_0000_0afe_babe, 0x0000_0000_0fcf_8494),
            (15, 0x0000_0000_0000_0001, 0x0000_0000_3d91_34fa),
            (15, 0x0000_0000_3fff_ffff, 0x0000_0000_1934_0601),
            (15, 0x0000_0000_0afe_babe, 0x0000_0000_1276_6ce0),
            (16, 0x0000_0000_0000_0001, 0x0000_0000_e3b9_227b),
            (16, 0x0000_0000_ffff_ffff, 0x0000_0000_9336_44be),
            (16, 0x0000_0000_cafe_babe, 0x0000_0000_3fb0_c1f8),
            (17, 0x0000_0000_0000_0001, 0x0000_0000_482c_eaa2),
            (17, 0x0000_0003_ffff_ffff, 0x0000_0000_7f22_ba82),
            (17, 0x0000_0003_cafe_babe, 0x0000_0000_b07b_22ea),
            (18, 0x0000_0000_0000_0001, 0x0000_000b_0c02_4cd3),
            (18, 0x0000_000f_ffff_ffff, 0x0000_0007_3089_5de5),
            (18, 0x0000_000f_cafe_babe, 0x0000_0005_054c_18a5),
            (19, 0x0000_0000_0000_0001, 0x0000_002c_78cf_0b6e),
            (19, 0x0000_003f_ffff_ffff, 0x0000_0022_55f2_50de),
            (19, 0x0000_002f_cafe_babe, 0x0000_0025_b82d_fa11),
            (20, 0x0000_0000_0000_0001, 0x0000_00e7_fe18_ea9f),
            (20, 0x0000_00ff_ffff_ffff, 0x0000_003b_b672_fd8e),
            (20, 0x0000_00ef_cafe_babe, 0x0000_0082_b1af_e6fb),
            (21, 0x0000_0000_0000_0001, 0x0000_032c_169e_af33),
            (21, 0x0000_03ff_ffff_ffff, 0x0000_007a_3732_2833),
            (21, 0x0000_02ef_cafe_babe, 0x0000_03de_058d_a99c),
            (22, 0x0000_0000_0000_0001, 0x0000_05d8_ad9a_6eed),
            (22, 0x0000_0fff_ffff_ffff, 0x0000_0ed3_62c3_1055),
            (22, 0x0000_0eef_cafe_babe, 0x0000_0e0f_32ed_685b),
            (23, 0x0000_0000_0000_0001, 0x0000_2807_86e0_c6ee),
            (23, 0x0000_3fff_ffff_ffff, 0x0000_2161_e330_0cce),
            (23, 0x0000_3eef_cafe_babe, 0x0000_0d40_14d6_8a2e),
            (24, 0x0000_0000_0000_0001, 0x0000_9f95_2246_3a7b),
            (24, 0x0000_ffff_ffff_ffff, 0x0000_9355_e893_2093),
            (24, 0x0000_beef_cafe_babe, 0x0000_b37b_60ac_07db),
            (25, 0x0000_0000_0000_0001, 0x0001_622a_39fa_2972),
            (25, 0x0003_ffff_ffff_ffff, 0x0003_f73d_f642_b6b5),
            (25, 0x0001_beef_cafe_babe, 0x0002_b1a8_e6c9_215e),
            (26, 0x0000_0000_0000_0001, 0x000d_a6a4_fe4b_5136),
            (26, 0x000f_ffff_ffff_ffff, 0x000f_ee7b_ec9c_2b75),
            (26, 0x000d_beef_cafe_babe, 0x0004_0a2e_f891_f6c2),
            (27, 0x0000_0000_0000_0001, 0x0027_cd38_de05_305b),
            (27, 0x003f_ffff_ffff_ffff, 0x000a_d2e9_39df_acce),
            (27, 0x002d_beef_cafe_babe, 0x0013_37e7_e02e_15c0),
            (28, 0x0000_0000_0000_0001, 0x0049_9fac_f20c_3f1f),
            (28, 0x00ff_ffff_ffff_ffff, 0x0040_9bc3_d378_6efb),
            (28, 0x00ad_beef_cafe_babe, 0x0093_ecc5_7fcf_8cfc),
            (29, 0x0000_0000_0000_0001, 0x0177_08c0_53b6_e873),
            (29, 0x03ff_ffff_ffff_ffff, 0x030e_514f_2b8e_0271),
            (29, 0x02ad_beef_cafe_babe, 0x0306_cdf2_35c2_b279),
            (30, 0x0000_0000_0000_0001, 0x0a56_be2e_d4b2_fb09),
            (30, 0x0fff_ffff_ffff_ffff, 0x07da_ce50_a5bd_6404),
            (30, 0x0ead_beef_cafe_babe, 0x0b29_4e77_357e_d53a),
            (31, 0x0000_0000_0000_0001, 0x383b_9552_6003_e460),
            (31, 0x3fff_ffff_ffff_ffff, 0x0173_c853_9ea4_37ce),
            (31, 0x1ead_beef_cafe_babe, 0x0823_3bb6_8d82_1ea5),
            (32, 0x0000_0000_0000_0001, 0x5692_161d_100b_05e5),
            (32, 0xffff_ffff_ffff_ffff, 0xb4d0_55fc_f2cb_bd7b),
            (32, 0xdead_beef_cafe_babe, 0x7ad6_664f_09ff_e52c),
        ];
        let mut seen_k = [false; MAX_K_U64 + 1];
        for &(k, x, want_y) in u64_vectors {
            seen_k[k] = true;
            let s64 = KmerSpace64::new(k);
            let s128 = KmerSpace128::new(k);
            assert_eq!(s64.mix(x), want_y, "u64 mix mismatch at k={k} x={x:#x}");
            assert_eq!(
                s64.unmix(want_y),
                x,
                "u64 unmix mismatch at k={k} y={want_y:#x}"
            );
            assert_eq!(
                s128.mix(x as u128),
                want_y as u128,
                "u128 parity mix mismatch at k={k}"
            );
            assert_eq!(
                s128.unmix(want_y as u128),
                x as u128,
                "u128 parity unmix mismatch at k={k}"
            );
        }
        for (k, &covered) in seen_k.iter().enumerate().take(MAX_K_U64 + 1).skip(MIN_K) {
            assert!(covered, "missing golden u64 vector for k={k}");
        }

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
        let p1_extra = parse_spss_header_phase1(&spss_head, 89)
            .expect("empty spss phase1 before phase2 lengths_byte_len check");
        assert_eq!(
            parse_spss_layout_phase2(&p1_extra, 89, &1u64.to_le_bytes()),
            Err(HeaderError::InconsistentMetadata)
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
        let b6 = bucket_of_u64(mixed_6 as u64, 6, BUCKET_BITS);
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, pal_6, Some(b6), None),
            Ok(())
        );
        assert_eq!(
            validate_spss_write_key(6, 16, mixed_6, pal_6, Some(b6), None),
            Err(HeaderError::KeyWidthMismatch)
        );
        // Strictly ascending order and bucket membership checks (k <= 32).
        if mixed_6 > 0 {
            assert_eq!(
                validate_spss_write_key(6, 8, mixed_6, pal_6, Some(b6), Some(mixed_6 - 1)),
                Ok(())
            );
        }
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, pal_6, Some(b6), Some(mixed_6)),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, pal_6, Some(b6), Some(mixed_6 + 1)),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, pal_6, Some((b6 + 1) % BUCKETS), None),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, pal_6, Some(BUCKETS), None),
            Err(HeaderError::OutOfRange)
        );

        let pal_32 = pack_acgt_u128(&"ACGT".repeat(8));
        let s32 = KmerSpace64::new(32);
        assert_eq!(s32.reverse_complement(pal_32 as u64) as u128, pal_32);
        let mixed_32 = s32.mix(pal_32 as u64) as u128;
        assert_eq!(
            validate_spss_write_key(32, 8, mixed_32, pal_32, None, None),
            Ok(())
        );

        let pal_34_seq = format!("A{}T", "ACGT".repeat(8));
        let pal_34 = pack_acgt_u128(&pal_34_seq);
        let s34 = KmerSpace128::new(34);
        assert_eq!(s34.reverse_complement(pal_34), pal_34);
        let mixed_34 = s34.mix(pal_34);
        assert_eq!(s34.unmix(mixed_34), pal_34);
        let b34 = bucket_of_u128(mixed_34, 34, BUCKET_BITS);
        assert_eq!(
            validate_spss_write_key(34, 16, mixed_34, pal_34, Some(b34), Some(mixed_34 - 1)),
            Ok(())
        );
        assert_eq!(
            validate_spss_write_key(34, 16, mixed_34, pal_34, Some(b34), Some(mixed_34)),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_write_key(34, 16, mixed_34, pal_34, Some(b34), Some(mixed_34 + 1)),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_write_key(34, 16, mixed_34, pal_34, Some((b34 + 1) % BUCKETS), None),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_spss_write_key(34, 16, mixed_34, pal_34, Some(BUCKETS), None),
            Err(HeaderError::OutOfRange)
        );
        assert_eq!(
            validate_spss_write_key(34, 8, mixed_34, pal_34, None, None),
            Err(HeaderError::KeyWidthMismatch)
        );

        let pal_64 = pack_acgt_u128(&"ACGT".repeat(16));
        let s64 = KmerSpace128::new(64);
        assert_eq!(s64.reverse_complement(pal_64), pal_64);
        let mixed_64 = s64.mix(pal_64);
        assert_eq!(
            validate_spss_write_key(64, 16, mixed_64, pal_64, None, None),
            Ok(())
        );

        // Non-canonical key (raw > rc) must be rejected.
        let non_canon_6 = pack_acgt_u128("TTTTTT");
        assert!(non_canon_6 > s6.reverse_complement(non_canon_6 as u64) as u128);
        assert_eq!(
            validate_spss_write_key(6, 8, mixed_6, non_canon_6, None, None),
            Err(HeaderError::InconsistentMetadata)
        );

        // Largest valid key (4^k - 1) must be accepted for mixed and rejected
        // only as non-canonical for raw; out-of-range keys (>= 4^k) must be
        // rejected with OutOfRange.
        for k in [5usize, 31, 32, 33, 61, 64] {
            let width = if k <= MAX_K_U64 { 8 } else { 16 };
            let mask = if 2 * k == 128 {
                u128::MAX
            } else {
                (1u128 << (2 * k)) - 1
            };
            assert_eq!(
                validate_spss_write_key(k, width, mask, 0, Some(BUCKETS - 1), Some(mask - 1)),
                Ok(())
            );
            assert_eq!(
                validate_spss_write_key(k, width, 0, mask, None, None),
                Err(HeaderError::InconsistentMetadata)
            );
            if k < MAX_K {
                let too_big = 1u128 << (2 * k);
                assert_eq!(
                    validate_spss_write_key(k, width, too_big, 0, None, None),
                    Err(HeaderError::OutOfRange)
                );
                assert_eq!(
                    validate_spss_write_key(k, width, 0, too_big, None, None),
                    Err(HeaderError::OutOfRange)
                );
            }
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

    #[test]
    fn rolling_reverse_complement_all_k_5_to_64() {
        for k in MIN_K..=MAX_K_U64 {
            let (_, mask, _) = k64_bits_mask_shifts(k);
            for &seed in &[0u64, 1, mask, 0x1234_5678_9abc_def0 & mask] {
                let rev = reverse_complement_u64(seed, k);
                for base in 0u8..=3 {
                    let (next_fwd, next_rev) = rolling_step_u64(seed, rev, base, k, mask);
                    assert_eq!(
                        next_rev,
                        reverse_complement_u64(next_fwd, k),
                        "u64 rolling rc mismatch at k={k} base={base}"
                    );
                }
            }
        }
        for k in MIN_K..=MAX_K {
            let (_, mask, _) = k128_bits_mask_shifts(k);
            for &seed in &[
                0u128,
                1,
                mask,
                0x0123_4567_89ab_cdef_fedc_ba98_7654_3210 & mask,
            ] {
                let rev = reverse_complement_u128(seed, k);
                for base in 0u8..=3 {
                    let (next_fwd, next_rev) = rolling_step_u128(seed, rev, base, k, mask);
                    assert_eq!(
                        next_rev,
                        reverse_complement_u128(next_fwd, k),
                        "u128 rolling rc mismatch at k={k} base={base}"
                    );
                }
            }
        }
    }

    #[test]
    fn header_and_guard_accept_and_reject_boundaries() {
        // Modality 3 must be rejected directly and in every header format.
        assert_eq!(InputModality::from_byte(0), Ok(InputModality::Unknown));
        assert_eq!(InputModality::from_byte(1), Ok(InputModality::Assembly));
        assert_eq!(InputModality::from_byte(2), Ok(InputModality::Reads));
        assert_eq!(
            InputModality::from_byte(3),
            Err(HeaderError::InvalidModality)
        );

        // .grk header accept, reserved bytes 28..40, truncation, and shortest valid bucket.
        let grk_table_len = ((BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
        let grk_min_len = (GRK_HEADER_LEN as u64) + grk_table_len;
        let mut grk_head = [0u8; GRK_HEADER_LEN];
        grk_head[0..8].copy_from_slice(MAGIC_GRKSET);
        grk_head[8] = 31;
        grk_head[9] = BUCKET_BITS as u8;
        grk_head[10] = 8;
        grk_head[11] = InputModality::Assembly as u8;
        assert!(parse_grk_header(&grk_head, grk_min_len).is_ok());
        assert_eq!(
            parse_grk_header(&grk_head, grk_min_len - 1),
            Err(HeaderError::Truncated)
        );
        assert_eq!(
            parse_grk_header(&grk_head[..GRK_HEADER_LEN - 1], grk_min_len),
            Err(HeaderError::Truncated)
        );
        let mut grk_bad_res = grk_head;
        grk_bad_res[39] = 1;
        assert_eq!(
            parse_grk_header(&grk_bad_res, grk_min_len),
            Err(HeaderError::NonZeroReserved)
        );
        let mut grk_bad_mod = grk_head;
        grk_bad_mod[11] = 3;
        assert_eq!(
            parse_grk_header(&grk_bad_mod, grk_min_len),
            Err(HeaderError::InvalidModality)
        );

        assert_eq!(validate_grk_bucket_step(0, 2, 1, 0), Ok((2, 1)));
        assert_eq!(validate_grk_bucket_step(0, 2, 8, 0), Ok((2, 8)));
        assert_eq!(validate_grk_bucket_step(0, 3, 9, 0), Ok((3, 9)));
        assert_eq!(
            validate_grk_bucket_step(0, 1, 1, 0),
            Err(HeaderError::Truncated)
        );
        assert_eq!(
            validate_grk_bucket_step(0, 2, 9, 0),
            Err(HeaderError::Truncated)
        );
        assert_eq!(
            validate_grk_read_bucket(BUCKETS - 1, grk_min_len, 0, 2),
            Ok((2, grk_min_len))
        );
        assert_eq!(
            validate_grk_read_bucket(BUCKETS, grk_min_len, 0, 2),
            Err(HeaderError::OutOfRange)
        );

        // .ktab reserved bytes 44..48, key_off_0 != 0, Rice limit, and all-one count mode.
        let ktab_table_len = (2 * (BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
        let ktab_key_start = (KTAB_HEADER_LEN as u64) + ktab_table_len;
        let ktab_file_len = ktab_key_start + 16;
        let mut ktab_head = [0u8; KTAB_HEADER_LEN];
        ktab_head[0..8].copy_from_slice(MAGIC_KTAB);
        ktab_head[8] = 31;
        ktab_head[9] = BUCKET_BITS as u8;
        ktab_head[10] = 8;
        ktab_head[12] = InputModality::Reads as u8;
        ktab_head[16..20].copy_from_slice(&1u32.to_le_bytes());
        ktab_head[20..24].copy_from_slice(&4u32.to_le_bytes());
        ktab_head[24..32].copy_from_slice(&4u64.to_le_bytes());
        assert!(parse_ktab_header(&ktab_head, ktab_file_len).is_ok());
        let mut ktab_bad_res = ktab_head;
        ktab_bad_res[47] = 1;
        assert_eq!(
            parse_ktab_header(&ktab_bad_res, ktab_file_len),
            Err(HeaderError::NonZeroReserved)
        );
        assert_eq!(
            validate_ktab_sections(ktab_file_len, ktab_key_start, false, 0, 10, 0, 6),
            Ok(ktab_key_start + 10)
        );
        assert_eq!(
            validate_ktab_sections(ktab_file_len, ktab_key_start, false, 1, 10, 0, 6),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_ktab_sections(ktab_file_len, ktab_key_start, false, 0, 10, 1, 6),
            Err(HeaderError::InconsistentMetadata)
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 2, 0, 0, 1, true, 0),
            Ok((2, 0, 1))
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 2, 0, 0, 8, true, 0),
            Ok((2, 0, 8))
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 1, 0, 0, 1, true, 0),
            Err(HeaderError::Truncated)
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 2, 0, 1, 1, false, 0),
            Ok((2, 1, 1))
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 2, 0, 1, 8, false, 0),
            Ok((2, 1, 8))
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 1, 0, 1, 1, false, 0),
            Err(HeaderError::Truncated)
        );
        assert_eq!(
            validate_ktab_bucket_step(0, 2, 0, 0, 1, false, 0),
            Err(HeaderError::Truncated)
        );

        for k in MIN_K..=MAX_K {
            let low_bits = 2 * k as u32 - BUCKET_BITS;
            let min_bytes = 1 + ((low_bits + 1) as usize).div_ceil(8);
            assert_eq!(
                validate_decode_bucket_keys_guard(k, 0, 1, min_bytes, low_bits as u8),
                Ok(low_bits)
            );
            assert_eq!(
                validate_decode_bucket_keys_guard(k, 0, 1, min_bytes + 32, (low_bits + 1) as u8),
                Err(HeaderError::OutOfRange)
            );
        }
        assert_eq!(validate_decode_bucket_keys_guard(31, 0, 1, 2, 0), Ok(0));
        assert_eq!(validate_decode_bucket_keys_guard(31, 0, 8, 2, 0), Ok(0));
        assert_eq!(
            validate_decode_bucket_counts_guard(10, false, 1, COUNT_MODE_ALL_ONE),
            Ok(10)
        );
        assert_eq!(
            validate_decode_bucket_counts_guard(10, false, 2, COUNT_MODE_ALL_ONE),
            Err(HeaderError::InconsistentMetadata)
        );

        // .prof.bin reserved byte 11 and record with n_pos == seq_len accepted vs seq_len + 1 rejected.
        let mut prof_head = [0u8; PROF_HEADER_LEN];
        prof_head[0..8].copy_from_slice(MAGIC_PROF1);
        prof_head[8] = 31;
        prof_head[9] = InputModality::Reads as u8;
        prof_head[12..16].copy_from_slice(&3u32.to_le_bytes());
        prof_head[16..24].copy_from_slice(&1u64.to_le_bytes());
        prof_head[24..32].copy_from_slice(&86u64.to_le_bytes());
        let prof_file_len = (PROF_HEADER_LEN as u64) + PROF_MIN_RECORD_BYTES + 1;
        assert!(parse_profile_header(&prof_head, prof_file_len).is_ok());
        let mut prof_bad_res = prof_head;
        prof_bad_res[11] = 1;
        assert_eq!(
            parse_profile_header(&prof_bad_res, prof_file_len),
            Err(HeaderError::NonZeroReserved)
        );

        let len_zero = 0u32.to_le_bytes();
        let mut eq_meta = [0u8; 24];
        eq_meta[0..8].copy_from_slice(&86u64.to_le_bytes());
        eq_meta[8..16].copy_from_slice(&86u64.to_le_bytes());
        eq_meta[16..24].copy_from_slice(&1u64.to_le_bytes());
        let rec = validate_profile_record_header(0, PROF_MIN_RECORD_BYTES + 1, &len_zero, &eq_meta)
            .expect("n_pos == seq_len accepted");
        assert_eq!((rec.seq_len, rec.n_pos, rec.payload_len), (86, 86, 1));
        let mut over_meta = eq_meta;
        over_meta[0..8].copy_from_slice(&85u64.to_le_bytes());
        assert_eq!(
            validate_profile_record_header(0, PROF_MIN_RECORD_BYTES + 1, &len_zero, &over_meta),
            Err(HeaderError::InconsistentMetadata)
        );

        // .spss non-empty header with n_simplitigs == n_kmers and exact last simplitig step.
        let mut spss_head = [0u8; SPSS_HEADER_LEN];
        spss_head[0..8].copy_from_slice(MAGIC_SPSS1);
        spss_head[8] = 31;
        spss_head[9] = InputModality::Assembly as u8;
        spss_head[16..24].copy_from_slice(&4u64.to_le_bytes());
        spss_head[24..32].copy_from_slice(&4u64.to_le_bytes());
        spss_head[32..40].copy_from_slice(&124u64.to_le_bytes());
        let spss_file_len = (SPSS_HEADER_LEN as u64) + 8 + 4 + 31;
        let sp1 =
            parse_spss_header_phase1(&spss_head, spss_file_len).expect("n_simplitigs == n_kmers");
        assert!(parse_spss_layout_phase2(&sp1, spss_file_len, &4u64.to_le_bytes()).is_ok());

        let mut spss_over_simps = spss_head;
        spss_over_simps[24..32].copy_from_slice(&5u64.to_le_bytes());
        spss_over_simps[32..40].copy_from_slice(&154u64.to_le_bytes());
        assert_eq!(
            parse_spss_header_phase1(&spss_over_simps, spss_file_len + 64),
            Err(HeaderError::InconsistentMetadata)
        );

        assert_eq!(
            validate_spss_simplitig_len_step(31, 5, 100, 136),
            Ok((36, 136))
        );
        assert_eq!(
            validate_spss_simplitig_len_step(31, 6, 100, 136),
            Err(HeaderError::InconsistentMetadata)
        );

        // ULEB128 10th-byte boundary (`0x01` accepts u64::MAX, `0x02` overflows).
        let max_uleb = [0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x01];
        let mut pos = 0usize;
        assert_eq!(get_uleb(&max_uleb, &mut pos), Ok(u64::MAX));
        assert_eq!(pos, 10);
        let ovf_uleb = [0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x02];
        let mut pos2 = 0usize;
        assert_eq!(get_uleb(&ovf_uleb, &mut pos2), Err(HeaderError::Overflow));
    }

    /// Minimal zero-dependency FIPS 180-4 SHA-256 helper used strictly by the
    /// live-engine drift test below.
    fn sha256_hex(input: &[u8]) -> String {
        const K: [u32; 64] = [
            0x428a_2f98,
            0x7137_4491,
            0xb5c0_fbcf,
            0xe9b5_dba5,
            0x3956_c25b,
            0x59f1_11f1,
            0x923f_82a4,
            0xab1c_5ed5,
            0xd807_aa98,
            0x1283_5b01,
            0x2431_85be,
            0x550c_7dc3,
            0x72be_5d74,
            0x80de_b1fe,
            0x9bdc_06a7,
            0xc19b_f174,
            0xe49b_69c1,
            0xefbe_4786,
            0x0fc1_9dc6,
            0x240c_a1cc,
            0x2de9_2c6f,
            0x4a74_84aa,
            0x5cb0_a9dc,
            0x76f9_88da,
            0x983e_5152,
            0xa831_c66d,
            0xb003_27c8,
            0xbf59_7fc7,
            0xc6e0_0bf3,
            0xd5a7_9147,
            0x06ca_6351,
            0x1429_2967,
            0x27b7_0a85,
            0x2e1b_2138,
            0x4d2c_6dfc,
            0x5338_0d13,
            0x650a_7354,
            0x766a_0abb,
            0x81c2_c92e,
            0x9272_2c85,
            0xa2bf_e8a1,
            0xa81a_664b,
            0xc24b_8b70,
            0xc76c_51a3,
            0xd192_e819,
            0xd699_0624,
            0xf40e_3585,
            0x106a_a070,
            0x19a4_c116,
            0x1e37_6c08,
            0x2748_774c,
            0x34b0_bcb5,
            0x391c_0cb3,
            0x4ed8_aa4a,
            0x5b9c_ca4f,
            0x682e_6ff3,
            0x748f_82ee,
            0x78a5_636f,
            0x84c8_7814,
            0x8cc7_0208,
            0x90be_fffa,
            0xa450_6ceb,
            0xbef9_a3f7,
            0xc671_78f2,
        ];
        let mut h: [u32; 8] = [
            0x6a09_e667,
            0xbb67_ae85,
            0x3c6e_f372,
            0xa54f_f53a,
            0x510e_527f,
            0x9b05_688c,
            0x1f83_d9ab,
            0x5be0_cd19,
        ];

        let bit_len = (input.len() as u64) * 8;
        let mut padded = Vec::with_capacity(input.len() + 72);
        padded.extend_from_slice(input);
        padded.push(0x80);
        while (padded.len() % 64) != 56 {
            padded.push(0);
        }
        padded.extend_from_slice(&bit_len.to_be_bytes());

        for chunk in padded.as_chunks::<64>().0 {
            let mut w = [0u32; 64];
            for i in 0..16 {
                w[i] = u32::from_be_bytes([
                    chunk[4 * i],
                    chunk[4 * i + 1],
                    chunk[4 * i + 2],
                    chunk[4 * i + 3],
                ]);
            }
            for i in 16..64 {
                let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
                let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
                w[i] = w[i - 16]
                    .wrapping_add(s0)
                    .wrapping_add(w[i - 7])
                    .wrapping_add(s1);
            }
            let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
            for i in 0..64 {
                let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
                let ch = (e & f) ^ ((!e) & g);
                let temp1 = hh
                    .wrapping_add(s1)
                    .wrapping_add(ch)
                    .wrapping_add(K[i])
                    .wrapping_add(w[i]);
                let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
                let maj = (a & b) ^ (a & c) ^ (b & c);
                let temp2 = s0.wrapping_add(maj);

                hh = g;
                g = f;
                f = e;
                e = d.wrapping_add(temp1);
                d = c;
                c = b;
                b = a;
                a = temp1.wrapping_add(temp2);
            }
            h[0] = h[0].wrapping_add(a);
            h[1] = h[1].wrapping_add(b);
            h[2] = h[2].wrapping_add(c);
            h[3] = h[3].wrapping_add(d);
            h[4] = h[4].wrapping_add(e);
            h[5] = h[5].wrapping_add(f);
            h[6] = h[6].wrapping_add(g);
            h[7] = h[7].wrapping_add(hh);
        }

        let mut out = String::with_capacity(64);
        for word in h {
            use std::fmt::Write as _;
            let _ = write!(&mut out, "{word:08x}");
        }
        out
    }

    /// Scans `src/<file>.rs:<start>-<end>` citations from a source file.
    fn extract_engine_citations(text: &str) -> Vec<(String, usize, usize)> {
        let bytes = text.as_bytes();
        let mut out = Vec::new();
        let mut i = 0usize;
        while i + 4 < bytes.len() {
            if &bytes[i..i + 4] == b"src/" {
                let prev_ok = i == 0
                    || !matches!(bytes[i - 1], b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'_' | b'/' | b'.');
                if prev_ok {
                    let mut j = i + 4;
                    while j < bytes.len()
                        && matches!(
                            bytes[j],
                            b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'_' | b'/' | b'.' | b'-'
                        )
                    {
                        j += 1;
                    }
                    let path_slice = &text[i..j];
                    if path_slice.ends_with(".rs") && j < bytes.len() && bytes[j] == b':' {
                        let start_digits = j + 1;
                        let mut k = start_digits;
                        while k < bytes.len() && bytes[k].is_ascii_digit() {
                            k += 1;
                        }
                        if k > start_digits && k < bytes.len() && bytes[k] == b'-' {
                            let end_digits = k + 1;
                            let mut m = end_digits;
                            while m < bytes.len() && bytes[m].is_ascii_digit() {
                                m += 1;
                            }
                            if m > end_digits {
                                let start: usize = text[start_digits..k].parse().unwrap();
                                let end: usize = text[end_digits..m].parse().unwrap();
                                out.push((path_slice.to_string(), start, end));
                                i = m;
                                continue;
                            }
                        }
                    }
                }
            }
            i += 1;
        }
        out
    }

    /// Detects any drift between live engine source ranges in the repository
    /// root and the mirrored kernels in `scripts/kcount-kani/src/*.rs`.
    #[test]
    fn cited_engine_ranges_match_pinned_hashes() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );

        const PINNED_ENGINE_RANGES: &[(&str, usize, usize, &str, &str)] = &[
            (
                "src/dna.rs",
                17,
                18,
                "MIN_K and MAX_K constants",
                "836114a1b94db4335c18f083449236d0555be1ac14a61a6be557b0aa2ad3b25e",
            ),
            (
                "src/dna.rs",
                38,
                76,
                "KmerSpace struct and KmerSpace::new",
                "b00f3b382b853196e4ea2aaa5c9fc1c3826fbf616d4c514714d598fb96a20253",
            ),
            (
                "src/dna.rs",
                78,
                126,
                "KmerSpace::bits, mask, mix, unmix, and for_each_canonical",
                "5b98753f3370b8e7ec3e212f8568e9c9992b25b6ee37ee823aec9abde4843d46",
            ),
            (
                "src/dna.rs",
                166,
                173,
                "KmerSpace::reverse_complement",
                "f5e187f9766d1712223dfc631f53164d446ecb460eb027a49e4ab047e2ef4e46",
            ),
            (
                "src/dna.rs",
                184,
                192,
                "undo_xorshift",
                "42b2926f88d00d123cac2bd90e008836c695ff40c1287ec51a2214a43169fc76",
            ),
            (
                "src/dna.rs",
                196,
                203,
                "inverse_mod_2_64",
                "28797f3c8a008a7969588d06bd03e20e5b4115193948aafe45f30938408d1590",
            ),
            (
                "src/dna.rs",
                370,
                378,
                "ref_rc reference loop",
                "29f7cd87617265939ec41c8c394cf685865fe7997e210b6c1d6eed8b911fec6e",
            ),
            (
                "src/kset.rs",
                22,
                23,
                "BUCKET_BITS and BUCKETS constants",
                "fcdb8357a4af0ef0dd9c524c1c25383b98c49534e7a8f79bf2c302e3460ce93f",
            ),
            (
                "src/kcount/key.rs",
                13,
                43,
                "key constants and MIX128 multipliers",
                "d847bbb6bf23b685533bb47af4e05888d2fe96a6c5e649ff40f838f647d13b14",
            ),
            (
                "src/kcount/key.rs",
                47,
                53,
                "reverse_complement_u64",
                "22aa6122c7d7b2ade5c79b22e27f34b0d6a64c9587a75dd43e8ab6cc967e5627",
            ),
            (
                "src/kcount/key.rs",
                57,
                65,
                "reverse_complement_u128",
                "f0a398f85789a081dd7f17cd1a560c42dbcde651f25ae6178f0f000485ee0244",
            ),
            (
                "src/kcount/key.rs",
                70,
                150,
                "KmerSpace64",
                "7c8410ab1d8607b5da764062d1a343381a628bd1b51585dfb2a021e1581bb51e",
            ),
            (
                "src/kcount/key.rs",
                158,
                166,
                "KmerSpace128 fields",
                "4f134d3a4ee75153cc2bc2098250c3a62181cbfd656977b532204cbd797dfd76",
            ),
            (
                "src/kcount/key.rs",
                169,
                201,
                "KmerSpace128::new",
                "ef2a04737fbf500e1f28a49b97a5958d9fd855efb7c6b5d7e127e53886369d29",
            ),
            (
                "src/kcount/key.rs",
                203,
                248,
                "KmerSpace128::bits, mask, mix, unmix, and reverse_complement",
                "5f358534d6449152eb1ab51fa0438b9396b49ff66a629e7740656818f3b14869",
            ),
            (
                "src/kcount/key.rs",
                268,
                316,
                "KmerSpace128::for_each_canonical and packed_2bit",
                "ab11133ccf240954a12126bdb933e37d86481c7a347bd3b2a76182eb8e37d142",
            ),
            (
                "src/kcount/key.rs",
                391,
                400,
                "u64 KmerKey::bucket_of and bucket_floor",
                "7d942447d48aecc824baf21f531a04d154c8a076938797384b2d4b3c80551581",
            ),
            (
                "src/kcount/key.rs",
                466,
                475,
                "u128 KmerKey::bucket_of and bucket_floor",
                "848d65bf91f876c5de0270b32b6611a2b936037880091c9be34e53a7a0b018d2",
            ),
            (
                "src/kcount/key.rs",
                498,
                506,
                "undo_xorshift_u128",
                "2833a07c1f18b2cfd73c20fef2d9818aae6bd62eb23dc86a5c00f7d9ee704391",
            ),
            (
                "src/kcount/key.rs",
                509,
                516,
                "inverse_mod_2_128",
                "fccaf1c4f0b7a8b31f3bee3a454f1ea06e01d3fa83a729e1b252ae8ca5167e5e",
            ),
            (
                "src/kcount/format.rs",
                32,
                100,
                "format constants and InputModality::from_byte",
                "fa1ddb25bbaf245e361251c5f593c20f21daf7463ab4c7b7d1249e6fd597fe88",
            ),
            (
                "src/kcount/format.rs",
                534,
                564,
                "decode_bucket_keys pre-allocation guard",
                "2f351418204d66ab58e0e7e5d951643aae207f52fc160e36d58417be14afb6a8",
            ),
            (
                "src/kcount/format.rs",
                664,
                775,
                "decode_bucket_counts pre-allocation guard and modes",
                "47439d196ec2c979e6ab21e39fac38fb196301f664de2ee4df51f82dcfb64b34",
            ),
            (
                "src/kcount/format.rs",
                965,
                1007,
                "write_ktab_from_buckets count-summary validation",
                "e3b7286cd7fa0b5094243a0524745d20bf6720c5533a59a897fd6d1656084432",
            ),
            (
                "src/kcount/format.rs",
                1204,
                1261,
                "parse_grk_parts header validation",
                "eb5e8dfd6ecb6918770ff62e3924bcf8a5515e70aa9fef088284be191c558263",
            ),
            (
                "src/kcount/format.rs",
                1291,
                1327,
                "parse_grk_parts bucket offset and count validation",
                "f65f31ff37400ce6d251389a4a75112a4a75716c6eba3fbf3e90c6c2d1fc841f",
            ),
            (
                "src/kcount/format.rs",
                1458,
                1503,
                "GrKsetReader::read_verified_key_bucket and read_bucket",
                "4734bb4f9608ac027f0c19e1dd7a99b98a50239458ea2ad1da0dad3f567c25e4",
            ),
            (
                "src/kcount/format.rs",
                1596,
                1706,
                "parse_ktab_parts header validation",
                "0b2aa4c5ec8e3c4ec7d960006992824796e7ed6e81425d69d683df35298d3e4a",
            ),
            (
                "src/kcount/format.rs",
                1743,
                1755,
                "parse_ktab_parts section-length validation",
                "7d60e69299db4001a1313de81396fcac32586dc869c77355804f1d07f8a0d5e9",
            ),
            (
                "src/kcount/format.rs",
                1757,
                1803,
                "parse_ktab_parts per-bucket validation",
                "9064387f155727ccfe56cdfeb1b98ff65bc09afdf434ea1c1459e8cf43841b7d",
            ),
            (
                "src/kcount/format.rs",
                2080,
                2089,
                "KtabReader::read_bucket min_count check",
                "86c33abfc76e0623ae9162c9d4a2431b91fafa839cafa5c6f0f7821c83fb75e0",
            ),
            (
                "src/kcount/format.rs",
                2113,
                2131,
                "KtabReader::read_all decoded count-summary validation",
                "33b724fd903da3d8a00d9a029b53fe35193dadb11b205e3119cd64adf7a0978e",
            ),
            (
                "src/kcount/format.rs",
                2574,
                2611,
                "put_uleb, get_uleb, zigzag_encode, zigzag_decode",
                "cdd49c3eb74daf1f4e69b78fcae064574dddb37697b5bddea77f401a05130d7f",
            ),
            (
                "src/kcount/format.rs",
                2616,
                2635,
                "encode_profile_runs",
                "9cef3309d79f4c828abda63626c2fafe7bfd92983b85750c4d82d853edd46cf7",
            ),
            (
                "src/kcount/format.rs",
                2642,
                2662,
                "decode_profile_runs pre-allocation guard",
                "76c6dd17a7721799ac950b137fc98ec1183d790aaeac6906b17fcf1414b9f08c",
            ),
            (
                "src/kcount/format.rs",
                2668,
                2694,
                "decode_profile_runs single-entry step",
                "6c4e0bacbdf7d50116c73a74b36d942954377583b01e3001904aa1cabf6d334f",
            ),
            (
                "src/kcount/format.rs",
                2802,
                2889,
                "parse_profile_header_bytes and parse_profile_header",
                "08d325977c6921ad011addd598c9c077d5ad299b7cad4fa97ce63a6466abbac2",
            ),
            (
                "src/kcount/format.rs",
                3018,
                3022,
                "read_profiles_verified eager reserve cap",
                "322d081598dc5f493da3fbecb54357f2224caf98f72835f1067df31bb7b671dc",
            ),
            (
                "src/kcount/format.rs",
                3030,
                3091,
                "read_profiles_verified per-record header bounds",
                "33e076c2f2763af76f9ee56cff9f62be5e70f679150c51f77b5807517da05392",
            ),
            (
                "src/kcount/format.rs",
                3110,
                3132,
                "read_profiles_verified post-decode summary validation",
                "66f7af07c1669c0d1a7f4ecc1c3cf8042b877f34d17110dc971959d26f64dcc0",
            ),
            (
                "src/kcount/spss.rs",
                46,
                54,
                "SPSS header and digest slot constants",
                "1521b2997e061c234420ed0ce8756856e6b1654619ea6f2affde3b3e117d4569",
            ),
            (
                "src/kcount/spss.rs",
                134,
                157,
                "verify_spss_digest_slot_and_len",
                "a88f151bafa073fe8256ba01a056c0f6547026a4173b48d8a341a5db90a04063",
            ),
            (
                "src/kcount/spss.rs",
                547,
                583,
                "write_spss_from_mixed_inner key checks",
                "12bb021d4bf64f38ac7eb6446c3701154a73545cab056d8e596acac3e4c8c3d5",
            ),
            (
                "src/kcount/spss.rs",
                604,
                641,
                "validate_v1_bucket_keys",
                "f57795e654a8e35788ad36e75d9d3737217088649145322f79a331e76056d7d8",
            ),
            (
                "src/kcount/spss.rs",
                909,
                1003,
                "parse_spss_header_and_layout phase 1",
                "4ae9b44b6fcd7e8347f58be5770839b322ad23337f04b16374ea2879a8c96308",
            ),
            (
                "src/kcount/spss.rs",
                1014,
                1070,
                "parse_spss_header_and_layout phase 2",
                "cf57a0d844b4932c5a33298f1f67008c6f3308a8ea3e0c9e3d6c210f89aa5332",
            ),
            (
                "src/kcount/spss.rs",
                1093,
                1196,
                "PackedBaseStream sequential refill and finish",
                "0e58c036b1a4fc0f9983574a506105bdf15637c93c73b88093cedd27b181f503",
            ),
            (
                "src/kcount/spss.rs",
                1238,
                1254,
                "open_spss_stream_with_header_check simplitig length step",
                "724f7ff736deeb6914bb31be64d0ae24a0bbdb46edb655e32b1bef6c48f79ea0",
            ),
            (
                "src/kcount/superkmer.rs",
                1618,
                1628,
                "finalize_u32_count",
                "b6973d3ffe68d6527c74135d4ef3579e14f0feefd82a40b10a273fccadfb4c12",
            ),
        ];

        let manifest_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        let repo_root = manifest_dir.join("../..");

        let mut mismatches = Vec::new();
        for &(rel_path, start_line, end_line, label, expected_sha256) in PINNED_ENGINE_RANGES {
            let full_path = repo_root.join(rel_path);
            let raw = std::fs::read_to_string(&full_path)
                .unwrap_or_else(|e| panic!("failed to read {}: {e}", full_path.display()));
            let normalized = raw.replace("\r\n", "\n");
            let lines: Vec<&str> = normalized.split('\n').collect();
            assert!(
                start_line >= 1 && start_line <= end_line && end_line <= lines.len(),
                "pinned range out of bounds: {rel_path}:{start_line}-{end_line} ({label}), file has {} lines",
                lines.len()
            );
            let slice = lines[(start_line - 1)..end_line].join("\n");
            let actual = sha256_hex(slice.as_bytes());
            if actual != expected_sha256 {
                mismatches.push(format!(
                    "{rel_path}:{start_line}-{end_line} ({label}): expected {expected_sha256}, got {actual}"
                ));
            }
        }
        assert!(
            mismatches.is_empty(),
            "mirrored engine source drifted from pinned hashes:\n{}",
            mismatches.join("\n")
        );

        let harness_src_files = [
            "src/key_kernel.rs",
            "src/header_kernel.rs",
            "src/kani_proofs.rs",
            "src/lib.rs",
        ];
        let mut total_citations = 0usize;
        let mut uncovered = Vec::new();
        for rel in harness_src_files {
            let path = manifest_dir.join(rel);
            let text = std::fs::read_to_string(&path)
                .unwrap_or_else(|e| panic!("failed to read {}: {e}", path.display()));
            for (cited_path, start, end) in extract_engine_citations(&text) {
                total_citations += 1;
                let covered = PINNED_ENGINE_RANGES
                    .iter()
                    .any(|&(p_path, p_s, p_e, _, _)| {
                        p_path == cited_path && p_s <= start && end <= p_e
                    });
                if !covered {
                    uncovered.push(format!("{rel} cites {cited_path}:{start}-{end}"));
                }
            }
        }
        assert!(
            total_citations >= 30,
            "expected at least 30 engine citations across harness sources, found {total_citations}"
        );
        assert!(
            uncovered.is_empty(),
            "uncovered engine line citations found:\n{}",
            uncovered.join("\n")
        );
    }
}
