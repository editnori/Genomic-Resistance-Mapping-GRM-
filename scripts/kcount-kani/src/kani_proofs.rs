//! Kani CBMC symbolic proof harnesses for `grm kcount` bit-level and
//! checked-header-decoding kernels synchronized with `main` (`b69b11dd`).
//!
//! Coverage:
//! 1. Reverse complement SWAR == slow base-by-base loop across every `k = 5..=64`
//!    and every 64-bit / 128-bit input (including both `key.rs` and `dna.rs` SWAR
//!    orderings), plus involution and canonical symmetry.
//! 2. `key.rs` shift/arithmetic overflow freedom, range bounds, and exact rolling
//!    reverse-complement parity across every `k = 5..=64` and every input, plus
//!    symbolic bijectivity of `undo_xorshift`. 64/128-bit multiplication
//!    round-trip is proven compositionally via exact algebraic modular inversion
//!    `(m * inv) & mask == 1` in `cargo test` rather than bit-blasting 64/128-bit
//!    multiplication in CBMC.
//! 3. Checked header readers of `format.rs` (`.grk`, `.ktab`, `.prof.bin`) and
//!    `spss.rs` (`.spss`): valid acceptance, every engine field/reserved/modality
//!    check on accepted inputs, no panic, no integer overflow, no allocation sized
//!    past remaining bytes, `.ktab` `min_count` bounds (`min_count <= max_count_observed`
//!    and `min_count <= observed_min` when `n_kmers > 0`), `saturated_counts <= counts_at_cap`,
//!    exact key-width checks (`width_bytes == want_width`), strictly ascending
//!    order, bucket membership, `< 4^k`, and even-`k` palindrome acceptance
//!    (`x <= rc`), the `MAX_PROFILE_RUN = 256` RLE expansion cap
//!    (`decoded_counts <= 86 * payload_bytes`), `[48..80]` digest-slot bounds,
//!    and single-pass `PackedBaseStream` sequential refill and trailing zero-bit
//!    padding verification.
//! 4. Exact specification of `superkmer.rs` `finalize_u32_count`, `zigzag`, and `uleb128`.

use crate::header_kernel::*;
use crate::key_kernel::*;

// ===========================================================================
// 1. Reverse complement equivalence, involution, and canonical symmetry
// ===========================================================================

/// Proves for EVERY `k in 5..=32` and EVERY `x: u64`:
/// - Fast SWAR `reverse_complement_u64(x, k)` (`src/kcount/key.rs:47-53`) and
///   `dna_reverse_complement_u64(x, k)` (`src/dna.rs:166-173`) equal the slow
///   base-by-base loop `reverse_complement_u64_slow(x, k)` (including unmasked
///   high bits).
/// - Output has zero out-of-range bits above `2k` (`rc <= mask(k)`).
/// - For all masked k-mers `xm = x & mask(k)`:
///   - `rc(rc(xm)) == xm`
///   - `canonical(xm) == canonical(rc(xm))`
///   - `canonical(xm) <= xm` and `canonical(xm) <= rc(xm)`
/// - Zero shift or arithmetic overflow.
#[kani::proof]
#[kani::unwind(34)]
fn proof_rc_u64_swar_equals_slow_and_laws_all_k() {
    let k: usize = kani::any();
    kani::assume((MIN_K..=MAX_K_U64).contains(&k));
    let x: u64 = kani::any();

    let (_bits, mask, _shifts) = k64_bits_mask_shifts(k);

    let fast_any = reverse_complement_u64(x, k);
    let dna_fast_any = dna_reverse_complement_u64(x, k);
    let slow_any = reverse_complement_u64_slow(x, k);
    assert_eq!(fast_any, slow_any);
    assert_eq!(dna_fast_any, slow_any);
    assert!(fast_any <= mask);

    let xm = x & mask;
    let rc = reverse_complement_u64(xm, k);
    assert_eq!(rc, fast_any);
    assert!(rc <= mask);
    let rc_rc = reverse_complement_u64(rc, k);
    assert_eq!(rc_rc, xm);

    let canon_x = xm.min(rc);
    let canon_rc = rc.min(rc_rc);
    assert_eq!(canon_x, canon_rc);
    assert!(canon_x <= xm);
    assert!(canon_x <= rc);
    assert!(canon_x <= mask);
}

/// Proves for EVERY `k in 5..=64` (including `k = 33..=64` and boundary `k = 64`
/// where `2k = 128`) and EVERY `x: u128`:
/// - Fast SWAR `reverse_complement_u128(x, k)` equals `reverse_complement_u128_slow(x, k)`.
/// - Output has zero out-of-range bits above `2k` (`rc <= mask(k)`).
/// - Involution `rc(rc(xm)) == xm` and canonical symmetry across all `2^128`.
/// - Zero shift or arithmetic overflow.
#[kani::proof]
#[kani::unwind(66)]
fn proof_rc_u128_swar_equals_slow_and_laws_all_k() {
    let k: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&k));
    let x: u128 = kani::any();

    let (_bits, mask, _shifts) = k128_bits_mask_shifts(k);

    let fast_any = reverse_complement_u128(x, k);
    let slow_any = reverse_complement_u128_slow(x, k);
    assert_eq!(fast_any, slow_any);
    assert!(fast_any <= mask);

    let xm = x & mask;
    let rc = reverse_complement_u128(xm, k);
    assert_eq!(rc, fast_any);
    assert!(rc <= mask);
    let rc_rc = reverse_complement_u128(rc, k);
    assert_eq!(rc_rc, xm);

    let canon_x = xm.min(rc);
    let canon_rc = rc.min(rc_rc);
    assert_eq!(canon_x, canon_rc);
    assert!(canon_x <= xm);
    assert!(canon_x <= rc);
    assert!(canon_x <= mask);
}

// ===========================================================================
// 2. key.rs shift/arithmetic overflow freedom & xorshift bijectivity (k=5..=64)
// ===========================================================================

/// Proves no shift or arithmetic overflow and no out-of-range high bits above
/// `2k` for `KmerSpace64` across EVERY `k in 5..=32`:
/// - `k64_bits_mask_shifts` (`bits`, `mask`, scaled shifts `s1, s2, s3`)
/// - `bucket_of_u64` and `bucket_floor_u64` across every valid `bucket_bits in 1..=2k`
/// - `rolling_step_u64` for every `fwd, rev <= mask` and `base_code in 0..=3`
/// - `packed_2bit_index_shift` for every valid `len` and `i < len`
#[kani::proof]
fn proof_key64_no_overflow_shifts_buckets_rolling_all_k() {
    let k: usize = kani::any();
    kani::assume((MIN_K..=MAX_K_U64).contains(&k));
    let (bits, mask, shifts) = k64_bits_mask_shifts(k);
    assert_eq!(bits, 2 * k as u32);
    assert!(bits >= 10 && bits <= 64);

    assert!(shifts[0] >= 1 && shifts[0] < bits);
    assert!(shifts[1] >= 1 && shifts[1] < bits);
    assert!(shifts[2] >= 1 && shifts[2] < bits);

    let bucket_bits: u32 = kani::any();
    kani::assume(bucket_bits >= 1 && bucket_bits <= bits);
    let x: u64 = kani::any();
    let xm = x & mask;
    let _b_any = bucket_of_u64(xm, k, bucket_bits);

    let b10 = bucket_of_u64(xm, k, BUCKET_BITS);
    assert!(b10 < BUCKETS);
    let floor = bucket_floor_u64(b10, k, BUCKET_BITS);
    assert!(floor <= xm);
    assert!(floor <= mask);
    assert_eq!(bucket_of_u64(floor, k, BUCKET_BITS), b10);

    let fwd = kani::any::<u64>() & mask;
    let rev = reverse_complement_u64(fwd, k);
    let base: u8 = kani::any();
    kani::assume(base <= 3);
    let (next_fwd, next_rev) = rolling_step_u64(fwd, rev, base, k, mask);
    assert!(next_fwd <= mask);
    assert!(next_rev <= mask);
    assert_eq!(next_rev, reverse_complement_u64(next_fwd, k));

    let rev_any = kani::any::<u64>() & mask;
    let (_, next_rev_any) = rolling_step_u64(fwd, rev_any, base, k, mask);
    assert!(next_rev_any <= mask);

    let len: usize = kani::any();
    let i: usize = kani::any();
    kani::assume(len >= k && i < len);
    let packed_byte: u8 = kani::any();
    let (byte_idx, bit_shift, code) = packed_2bit_index_shift(i, packed_byte);
    assert!(byte_idx < len.div_ceil(4));
    assert!(bit_shift <= 6);
    assert!(code <= 3);
}

/// Proves no shift or arithmetic overflow and no out-of-range high bits above
/// `2k` for `KmerSpace128` across EVERY `k in 5..=64` (including `k = 64`).
#[kani::proof]
fn proof_key128_no_overflow_shifts_buckets_rolling_all_k() {
    let k: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&k));
    let (bits, mask, shifts) = k128_bits_mask_shifts(k);
    assert_eq!(bits, 2 * k as u32);
    assert!(bits >= 10 && bits <= 128);

    assert!(shifts[0] >= 1 && shifts[0] < bits);
    assert!(shifts[1] >= 1 && shifts[1] < bits);
    assert!(shifts[2] >= 1 && shifts[2] < bits);
    assert!(shifts[3] >= 1 && shifts[3] < bits);

    let bucket_bits: u32 = kani::any();
    kani::assume(bucket_bits >= 1 && bucket_bits <= bits);
    let x: u128 = kani::any();
    let xm = x & mask;
    let _b_any = bucket_of_u128(xm, k, bucket_bits);

    let b10 = bucket_of_u128(xm, k, BUCKET_BITS);
    assert!(b10 < BUCKETS);
    let floor = bucket_floor_u128(b10, k, BUCKET_BITS);
    assert!(floor <= xm);
    assert!(floor <= mask);
    assert_eq!(bucket_of_u128(floor, k, BUCKET_BITS), b10);

    let fwd = kani::any::<u128>() & mask;
    let rev = reverse_complement_u128(fwd, k);
    let base: u8 = kani::any();
    kani::assume(base <= 3);
    let (next_fwd, next_rev) = rolling_step_u128(fwd, rev, base, k, mask);
    assert!(next_fwd <= mask);
    assert!(next_rev <= mask);
    assert_eq!(next_rev, reverse_complement_u128(next_fwd, k));

    let rev_any = kani::any::<u128>() & mask;
    let (_, next_rev_any) = rolling_step_u128(fwd, rev_any, base, k, mask);
    assert!(next_rev_any <= mask);
}

/// Proves symbolically over ALL `k in 5..=32` and ALL `2^64` masked values that
/// every scaled xorshift round of `KmerSpace64` is a bijection on `[0, mask(k)]`
/// with exact inverse `undo_xorshift_u64`, zero shift/loop overflow, and zero
/// out-of-range high bits above `2k`.
#[kani::proof]
#[kani::unwind(6)]
fn proof_undo_xorshift_u64_bijective_all_k() {
    let k: usize = kani::any();
    kani::assume((MIN_K..=MAX_K_U64).contains(&k));
    let (bits, mask, shifts) = k64_bits_mask_shifts(k);
    let idx: usize = kani::any();
    kani::assume(idx < 3);
    let s = shifts[idx];

    let x = kani::any::<u64>() & mask;
    let y = x ^ (x >> s);
    assert!(y <= mask);
    assert_eq!(undo_xorshift_u64(y, s, bits), x);

    let u = undo_xorshift_u64(x, s, bits);
    assert!(u <= mask);
    assert_eq!(u ^ (u >> s), x);
}

/// Proves symbolically over ALL `k in 33..=64` and ALL `2^128` masked values that
/// every scaled xorshift round of `KmerSpace128` is a bijection on `[0, mask(k)]`
/// with exact inverse `undo_xorshift_u128`, zero shift/loop overflow, and zero
/// out-of-range high bits above `2k`.
#[kani::proof]
#[kani::unwind(6)]
fn proof_undo_xorshift_u128_bijective_all_k() {
    let k: usize = kani::any();
    kani::assume((MAX_K_U64 + 1..=MAX_K).contains(&k));
    let (bits, mask, shifts) = k128_bits_mask_shifts(k);
    let idx: usize = kani::any();
    kani::assume(idx < 4);
    let s = shifts[idx];

    let x = kani::any::<u128>() & mask;
    let y = x ^ (x >> s);
    assert!(y <= mask);
    assert_eq!(undo_xorshift_u128(y, s, bits), x);

    let u = undo_xorshift_u128(x, s, bits);
    assert!(u <= mask);
    assert_eq!(u ^ (u >> s), x);
}

/// Proves no shift/arithmetic overflow and no out-of-range high bits above `2k`
/// across the complete 2-round `KmerSpace64` and 3-round `KmerSpace128` mixer
/// pipelines (abstracting multiplication outputs via `& mask` so CBMC verifies
/// all shift and mask invariants without bit-blasting 64/128-bit multiplication).
#[kani::proof]
#[kani::unwind(6)]
fn proof_mixer_pipeline_no_overflow_and_range_all_k() {
    let k64: usize = kani::any();
    kani::assume((MIN_K..=MAX_K_U64).contains(&k64));
    let (bits64, mask64, [s1, s2, s3]) = k64_bits_mask_shifts(k64);
    let mut x64 = kani::any::<u64>() & mask64;
    x64 ^= x64 >> s1;
    assert!(x64 <= mask64);
    x64 = kani::any::<u64>() & mask64;
    x64 ^= x64 >> s2;
    assert!(x64 <= mask64);
    x64 = kani::any::<u64>() & mask64;
    let mixed64 = x64 ^ (x64 >> s3);
    assert!(mixed64 <= mask64);

    let mut y64 = kani::any::<u64>() & mask64;
    y64 = undo_xorshift_u64(y64, s3, bits64);
    assert!(y64 <= mask64);
    y64 = kani::any::<u64>() & mask64;
    y64 = undo_xorshift_u64(y64, s2, bits64);
    assert!(y64 <= mask64);
    y64 = kani::any::<u64>() & mask64;
    let unmixed64 = undo_xorshift_u64(y64, s1, bits64);
    assert!(unmixed64 <= mask64);

    let k128: usize = kani::any();
    kani::assume((MAX_K_U64 + 1..=MAX_K).contains(&k128));
    let (bits128, mask128, [r1, r2, r3, r4]) = k128_bits_mask_shifts(k128);
    let mut x128: u128 = kani::any();
    x128 &= mask128;
    x128 ^= x128 >> r1;
    assert!(x128 <= mask128);
    x128 = kani::any::<u128>() & mask128;
    x128 ^= x128 >> r2;
    assert!(x128 <= mask128);
    x128 = kani::any::<u128>() & mask128;
    x128 ^= x128 >> r3;
    assert!(x128 <= mask128);
    x128 = kani::any::<u128>() & mask128;
    let mixed128 = x128 ^ (x128 >> r4);
    assert!(mixed128 <= mask128);

    let mut y128: u128 = kani::any();
    y128 &= mask128;
    y128 = undo_xorshift_u128(y128, r4, bits128);
    assert!(y128 <= mask128);
    y128 = kani::any::<u128>() & mask128;
    y128 = undo_xorshift_u128(y128, r3, bits128);
    assert!(y128 <= mask128);
    y128 = kani::any::<u128>() & mask128;
    y128 = undo_xorshift_u128(y128, r2, bits128);
    assert!(y128 <= mask128);
    y128 = kani::any::<u128>() & mask128;
    let unmixed128 = undo_xorshift_u128(y128, r1, bits128);
    assert!(unmixed128 <= mask128);
}

// ===========================================================================
// 3. Checked header readers of format.rs & spss.rs (no panic, no overflow,
//    no allocation sized past remaining_bytes, saturation & RLE invariants)
// ===========================================================================

/// `.grk` (`GRMKGR1\0`): EVERY byte string of length `0..=72` and EVERY `file_len: u64`.
#[kani::proof]
fn proof_grk_header_no_panic_and_alloc_bounds() {
    // 1. Valid built `.grk` header is accepted; boundary truncations and modality 3 are rejected.
    let vk: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&vk));
    let vmod: u8 = kani::any();
    kani::assume(vmod <= 2);
    let vwidth: u8 = if vk <= MAX_K_U64 { 8 } else { 16 };
    let vname_len: u32 = kani::any();
    kani::assume(vname_len <= 1024);
    let vtable_len = ((BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
    let vdata_start = (GRK_HEADER_LEN as u64) + (vname_len as u64) + vtable_len;
    let mut valid_head = [0u8; GRK_HEADER_LEN];
    valid_head[0..8].copy_from_slice(MAGIC_GRKSET);
    valid_head[8] = vk as u8;
    valid_head[9] = BUCKET_BITS as u8;
    valid_head[10] = vwidth;
    valid_head[11] = vmod;
    valid_head[24..28].copy_from_slice(&vname_len.to_le_bytes());

    let vh = parse_grk_header(&valid_head, vdata_start).expect("valid grk header accepted");
    assert_eq!(vh.k, vk);
    assert_eq!(vh.key_width, vwidth);
    assert_eq!(vh.data_start, vdata_start);
    assert_eq!(vh.payload_total, 0);
    assert!(parse_grk_header(&valid_head, vdata_start - 1).is_err());
    assert!(parse_grk_header(&valid_head[..GRK_HEADER_LEN - 1], vdata_start).is_err());
    assert!(InputModality::from_byte(3).is_err());
    let mut bad_mod = valid_head;
    bad_mod[11] = 3;
    assert_eq!(
        parse_grk_header(&bad_mod, vdata_start),
        Err(HeaderError::InvalidModality)
    );

    // 2. Arbitrary symbolic header and file length: every accepted header satisfies all engine checks.
    let head: [u8; GRK_HEADER_LEN] = kani::any();
    let len: usize = kani::any();
    kani::assume(len <= GRK_HEADER_LEN);
    let file_len: u64 = kani::any();

    if let Ok(h) = parse_grk_header(&head[..len], file_len) {
        assert_eq!(&head[..8], MAGIC_GRKSET);
        assert!((MIN_K..=MAX_K).contains(&h.k));
        assert_eq!(head[9] as u32, BUCKET_BITS);
        assert!(head[11] <= 2);
        assert_eq!(head[12..16], [0u8; 4]);
        assert_eq!(head[28..40], [0u8; 12]);
        assert_eq!(len, GRK_HEADER_LEN);
        assert!(file_len >= GRK_HEADER_LEN as u64);
        let want_width: u8 = if h.k <= MAX_K_U64 { 8 } else { 16 };
        assert_eq!(h.key_width, want_width);
        let remaining_after_header = file_len - GRK_HEADER_LEN as u64;

        assert!((h.name_len as u64) <= remaining_after_header);
        assert!((h.table_len as u64) <= remaining_after_header);
        assert!((h.name_len as u64) + (h.table_len as u64) <= remaining_after_header);
        assert_eq!(
            (GRK_HEADER_LEN as u64) + (h.name_len as u64) + (h.table_len as u64),
            h.data_start
        );
        assert!(h.data_start <= file_len);
        assert_eq!(h.data_start + h.payload_total, file_len);
    }
}

/// `.grk` per-bucket offset/count validation and bucket-read bounds over
/// arbitrary symbolic `u64`/`u32`/`usize`.
#[kani::proof]
fn proof_grk_bucket_step_and_read_bounds() {
    // 1. Shortest valid `.grk` bucket (`plen == 1 + count.div_ceil(8)`) is accepted;
    //    one byte shorter is rejected.
    assert_eq!(validate_grk_bucket_step(0, 2, 1, 0), Ok((2, 1)));
    assert_eq!(validate_grk_bucket_step(0, 2, 8, 0), Ok((2, 8)));
    assert!(validate_grk_bucket_step(0, 1, 1, 0).is_err());

    let sc: u32 = kani::any();
    kani::assume(sc > 0);
    let s_off: u64 = kani::any();
    let min_plen = 1u64 + (sc as u64).div_ceil(8);
    if let Some(s_next) = s_off.checked_add(min_plen) {
        assert_eq!(
            validate_grk_bucket_step(s_off, s_next, sc, 0),
            Ok((min_plen, sc as u64))
        );
        assert!(validate_grk_bucket_step(s_off, s_next - 1, sc, 0).is_err());
    }

    // 2. Arbitrary symbolic step and bucket-read bounds.
    let file_len: u64 = kani::any();
    let data_start: u64 = kani::any();
    kani::assume(data_start >= GRK_HEADER_LEN as u64 && data_start <= file_len);
    let payload_total = file_len - data_start;

    let off_b: u64 = kani::any();
    let off_next: u64 = kani::any();
    kani::assume(off_next <= payload_total);
    let count: u32 = kani::any();
    let sum_counts: u64 = kani::any();
    let bucket: usize = kani::any();

    assert_eq!(
        validate_grk_read_bucket(BUCKETS, data_start, 0, 0),
        Err(HeaderError::OutOfRange)
    );

    if let Ok((plen, new_sum)) = validate_grk_bucket_step(off_b, off_next, count, sum_counts) {
        assert!(off_b <= off_next);
        assert!(plen <= payload_total);
        assert_eq!(new_sum, sum_counts + count as u64);
        if count > 0 {
            assert!(plen >= 1);
            assert!((count as u128) <= 8 * ((plen - 1) as u128));
        } else {
            assert_eq!(plen, 0);
        }

        if let Ok((read_len, file_off)) =
            validate_grk_read_bucket(bucket, data_start, off_b, off_next)
        {
            assert!(bucket < BUCKETS);
            assert!((read_len as u64) <= payload_total);
            assert!((read_len as u64) <= file_len - GRK_HEADER_LEN as u64);
            assert!(file_off + (read_len as u64) <= file_len);
        }
    }
}

/// `.ktab` (`GRMKTB1\0`): EVERY byte string of length `0..=80`, EVERY `file_len: u64`,
/// section-length partition, exact key-width enforcement, `min_count <= max_count_observed`
/// and `min_count <= observed_min` when `n_kmers > 0`, and `saturated_counts <= counts_at_cap`.
#[kani::proof]
fn proof_ktab_header_and_sections_no_panic_and_alloc_bounds() {
    // 1. Valid built `.ktab` header + sections are accepted; `key_off_0 = 1` and modality 3 are rejected.
    let vk: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&vk));
    let vmod: u8 = kani::any();
    kani::assume(vmod <= 2);
    let vwidth: u8 = if vk <= MAX_K_U64 { 8 } else { 16 };
    let vtable_len = (2 * (BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
    let vkey_start = (KTAB_HEADER_LEN as u64) + vtable_len;
    let vfile_len = vkey_start + 16;
    let mut valid_head = [0u8; KTAB_HEADER_LEN];
    valid_head[0..8].copy_from_slice(MAGIC_KTAB);
    valid_head[8] = vk as u8;
    valid_head[9] = BUCKET_BITS as u8;
    valid_head[10] = vwidth;
    valid_head[11] = 0;
    valid_head[12] = vmod;
    valid_head[16..20].copy_from_slice(&1u32.to_le_bytes());
    valid_head[20..24].copy_from_slice(&5u32.to_le_bytes());
    valid_head[24..32].copy_from_slice(&4u64.to_le_bytes());

    let vh = parse_ktab_header(&valid_head, vfile_len).expect("valid ktab header accepted");
    assert_eq!(vh.k, vk);
    assert_eq!(vh.key_width, vwidth);
    assert_eq!(vh.key_data_start, vkey_start);
    assert_eq!(
        validate_ktab_sections(vfile_len, vh.key_data_start, false, 0, 10, 0, 6),
        Ok(vkey_start + 10)
    );
    assert!(validate_ktab_sections(vfile_len, vh.key_data_start, false, 1, 10, 0, 6).is_err());
    assert!(validate_ktab_sections(vfile_len, vh.key_data_start, false, 0, 10, 1, 6).is_err());
    assert!(InputModality::from_byte(3).is_err());
    let mut bad_mod = valid_head;
    bad_mod[12] = 3;
    assert_eq!(
        parse_ktab_header(&bad_mod, vfile_len),
        Err(HeaderError::InvalidModality)
    );

    // 2. Arbitrary symbolic header, sections, and decoded summary checks.
    let head: [u8; KTAB_HEADER_LEN] = kani::any();
    let len: usize = kani::any();
    kani::assume(len <= KTAB_HEADER_LEN);
    let file_len: u64 = kani::any();

    if let Ok(h) = parse_ktab_header(&head[..len], file_len) {
        assert_eq!(&head[..8], MAGIC_KTAB);
        assert!((MIN_K..=MAX_K).contains(&h.k));
        assert_eq!(head[9] as u32, BUCKET_BITS);
        assert_eq!(head[11] & !VALID_KTAB_FLAGS, 0);
        assert!(head[12] <= 2);
        assert_eq!(head[13..16], [0u8; 3]);
        assert_eq!(head[44..48], [0u8; 4]);
        assert_eq!(len, KTAB_HEADER_LEN);
        assert!(file_len >= KTAB_HEADER_LEN as u64);
        let want_width: u8 = if h.k <= MAX_K_U64 { 8 } else { 16 };
        assert_eq!(h.key_width, want_width);
        let remaining_after_header = file_len - KTAB_HEADER_LEN as u64;

        assert!((h.name_len as u64) <= remaining_after_header);
        assert!((h.table_len as u64) <= remaining_after_header);
        assert!((h.name_len as u64) + (h.table_len as u64) <= remaining_after_header);
        assert_eq!(
            (KTAB_HEADER_LEN as u64) + (h.name_len as u64) + (h.table_len as u64),
            h.key_data_start
        );
        assert!(h.key_data_start <= file_len);
        assert_eq!(h.saturated_flag, h.saturated_counts > 0);
        assert!(h.saturated_counts <= h.n_kmers);
        if h.n_kmers > 0 {
            assert!(h.min_count <= h.max_count_observed);
        } else {
            assert_eq!(h.max_count_observed, 0);
        }

        let key_off_0: u64 = kani::any();
        let key_data_len: u64 = kani::any();
        let count_off_0: u64 = kani::any();
        let count_data_len: u64 = kani::any();

        if let Ok(count_data_start) = validate_ktab_sections(
            file_len,
            h.key_data_start,
            h.presence_only,
            key_off_0,
            key_data_len,
            count_off_0,
            count_data_len,
        ) {
            assert_eq!(key_off_0, 0);
            assert_eq!(count_off_0, 0);
            if h.presence_only {
                assert_eq!(count_data_len, 0);
            }
            let body_remaining = file_len - h.key_data_start;
            assert!(key_data_len <= body_remaining);
            assert!(count_data_len <= body_remaining);
            assert_eq!(key_data_len + count_data_len, body_remaining);
            assert_eq!(h.key_data_start + key_data_len, count_data_start);
            assert_eq!(count_data_start + count_data_len, file_len);
        }

        // Enforce `min_count <= observed_min` (when `n_kmers > 0`) and
        // `saturated_counts <= counts_at_cap` against decoded count summaries.
        let observed_min: u32 = kani::any();
        let observed_max: u32 = kani::any();
        let counts_at_cap: u64 = kani::any();
        let meta_res =
            validate_ktab_decoded_counts_meta(&h, observed_min, observed_max, counts_at_cap);
        if meta_res.is_ok() {
            assert!(h.saturated_counts <= counts_at_cap);
            assert!(counts_at_cap <= h.n_kmers);
            assert_eq!(observed_max, h.max_count_observed);
            if h.n_kmers > 0 {
                assert!(h.min_count <= h.max_count_observed);
                assert!(h.min_count <= observed_min);
                assert!(observed_min <= observed_max);
            }
            if h.saturated_counts > 0 {
                assert!(counts_at_cap >= 1);
                assert_eq!(observed_max, MAX_COUNT);
                assert!(h.saturated_flag);
                assert!(!h.presence_only);
            }
            if h.presence_only {
                assert_eq!(h.saturated_counts, 0);
                assert!(observed_max <= 1);
            }
            if h.n_kmers == 0 {
                assert_eq!(counts_at_cap, 0);
                assert_eq!(h.saturated_counts, 0);
                assert_eq!(observed_max, 0);
            }
        }
        if h.saturated_counts > counts_at_cap {
            assert!(meta_res.is_err());
        }
        if h.n_kmers > 0 && h.min_count > observed_min {
            assert!(meta_res.is_err());
        }
    }
}

/// `.ktab` per-bucket offset/count validation step over arbitrary symbolic inputs.
#[kani::proof]
fn proof_ktab_bucket_step_no_overflow() {
    // 1. Shortest valid `.ktab` bucket (`klen == 1 + count.div_ceil(8)`,
    //    `clen == 0` when `presence_only` or `clen == 1` when `!presence_only`)
    //    is accepted; one byte shorter is rejected.
    assert_eq!(
        validate_ktab_bucket_step(0, 2, 0, 0, 1, true, 0),
        Ok((2, 0, 1))
    );
    assert_eq!(
        validate_ktab_bucket_step(0, 2, 0, 0, 8, true, 0),
        Ok((2, 0, 8))
    );
    assert!(validate_ktab_bucket_step(0, 1, 0, 0, 1, true, 0).is_err());

    assert_eq!(
        validate_ktab_bucket_step(0, 2, 0, 1, 1, false, 0),
        Ok((2, 1, 1))
    );
    assert_eq!(
        validate_ktab_bucket_step(0, 2, 0, 1, 8, false, 0),
        Ok((2, 1, 8))
    );
    assert!(validate_ktab_bucket_step(0, 1, 0, 1, 1, false, 0).is_err());
    assert!(validate_ktab_bucket_step(0, 2, 0, 0, 1, false, 0).is_err());

    let sc: u32 = kani::any();
    kani::assume(sc > 0);
    let s_koff: u64 = kani::any();
    let s_coff: u64 = kani::any();
    let s_pres: bool = kani::any();
    let min_klen = 1u64 + (sc as u64).div_ceil(8);
    let min_clen = if s_pres { 0u64 } else { 1u64 };
    if let (Some(s_knext), Some(s_cnext)) =
        (s_koff.checked_add(min_klen), s_coff.checked_add(min_clen))
    {
        assert_eq!(
            validate_ktab_bucket_step(s_koff, s_knext, s_coff, s_cnext, sc, s_pres, 0),
            Ok((min_klen, min_clen, sc as u64))
        );
        assert!(
            validate_ktab_bucket_step(s_koff, s_knext - 1, s_coff, s_cnext, sc, s_pres, 0).is_err()
        );
        if !s_pres {
            assert!(
                validate_ktab_bucket_step(s_koff, s_knext, s_coff, s_coff, sc, s_pres, 0).is_err()
            );
        }
    }

    // 2. Arbitrary symbolic step validation.
    let koff_b: u64 = kani::any();
    let koff_next: u64 = kani::any();
    let coff_b: u64 = kani::any();
    let coff_next: u64 = kani::any();
    let count: u32 = kani::any();
    let presence_only: bool = kani::any();
    let sum_counts: u64 = kani::any();

    if let Ok((klen, clen, new_sum)) = validate_ktab_bucket_step(
        koff_b,
        koff_next,
        coff_b,
        coff_next,
        count,
        presence_only,
        sum_counts,
    ) {
        assert_eq!(new_sum, sum_counts + count as u64);
        if count > 0 {
            assert!(klen >= 1);
            assert!((count as u128) <= 8 * ((klen - 1) as u128));
            if presence_only {
                assert_eq!(clen, 0);
            } else {
                assert!(clen >= 1);
            }
        } else {
            assert_eq!(klen, 0);
            assert_eq!(clen, 0);
        }
    }
}

/// `decode_bucket_keys` and `decode_bucket_counts` pre-allocation guards over
/// arbitrary symbolic inputs.
#[kani::proof]
fn proof_ktab_decode_guards_no_overflow() {
    // 1. Valid boundary cases for `validate_decode_bucket_keys_guard`:
    //    `r == low_bits` accepted, `r == low_bits + 1` rejected, shortest valid
    //    buckets (`r = 0, count = 1, payload_len = 2` and `count = 8, payload_len = 2`) accepted.
    let vk: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&vk));
    let low_bits = 2 * vk as u32 - BUCKET_BITS;
    let min_bytes = 1 + ((low_bits + 1) as usize).div_ceil(8);
    assert_eq!(
        validate_decode_bucket_keys_guard(vk, 0, 1, min_bytes, low_bits as u8),
        Ok(low_bits)
    );
    assert!(
        validate_decode_bucket_keys_guard(vk, 0, 1, min_bytes + 32, (low_bits + 1) as u8).is_err()
    );
    assert_eq!(validate_decode_bucket_keys_guard(31, 0, 1, 2, 0), Ok(0));
    assert_eq!(validate_decode_bucket_keys_guard(31, 0, 8, 2, 0), Ok(0));
    assert_eq!(validate_decode_bucket_keys_guard(31, 0, 0, 0, 0), Ok(0));

    let k: usize = kani::any();
    let bucket: usize = kani::any();
    let count: u32 = kani::any();
    let payload_len: usize = kani::any();
    let first_byte: u8 = kani::any();
    if let Ok(r) = validate_decode_bucket_keys_guard(k, bucket, count, payload_len, first_byte) {
        assert!((MIN_K..=MAX_K).contains(&k));
        assert!(bucket < BUCKETS);
        if count == 0 {
            assert_eq!(payload_len, 0);
            assert_eq!(r, 0);
        } else {
            assert!(payload_len >= 1);
            assert!(r <= 2 * k as u32 - BUCKET_BITS);
            assert!((count as u128) * ((r + 1) as u128) <= ((payload_len - 1) as u128) * 8);
            assert!((count as u128) <= ((payload_len - 1) as u128) * 8);
        }
    }

    // 2. Valid boundary cases for `validate_decode_bucket_counts_guard`:
    //    all-one (`bytes_len == 1` accepted, `bytes_len == 2` rejected), tiered,
    //    u16-escape, presence-only, and empty.
    assert_eq!(
        validate_decode_bucket_counts_guard(10, false, 1, COUNT_MODE_ALL_ONE),
        Ok(10)
    );
    assert!(validate_decode_bucket_counts_guard(10, false, 2, COUNT_MODE_ALL_ONE).is_err());
    assert_eq!(
        validate_decode_bucket_counts_guard(4, false, 5, COUNT_MODE_TIERED),
        Ok(4)
    );
    assert_eq!(
        validate_decode_bucket_counts_guard(4, false, 9, COUNT_MODE_U16_ESC),
        Ok(4)
    );
    assert_eq!(validate_decode_bucket_counts_guard(4, true, 0, 0), Ok(4));
    assert_eq!(validate_decode_bucket_counts_guard(0, false, 0, 0), Ok(0));

    let n: u32 = kani::any();
    let presence_only: bool = kani::any();
    let bytes_len: usize = kani::any();
    let mode: u8 = kani::any();
    if let Ok(n_usize) = validate_decode_bucket_counts_guard(n, presence_only, bytes_len, mode) {
        assert_eq!(n_usize, n as usize);
        if n == 0 || presence_only {
            assert_eq!(bytes_len, 0);
        } else {
            assert!(bytes_len >= 1);
            assert!(
                mode == COUNT_MODE_ALL_ONE
                    || mode == COUNT_MODE_TIERED
                    || mode == COUNT_MODE_U16_ESC
            );
            if mode == COUNT_MODE_ALL_ONE {
                assert_eq!(bytes_len, 1);
            } else if mode == COUNT_MODE_TIERED {
                assert!(n_usize <= bytes_len - 1);
            } else if mode == COUNT_MODE_U16_ESC {
                assert!((n_usize as u128) * 2 <= (bytes_len - 1) as u128);
            }
        }
    }
}

/// `.prof.bin` (`GRMPRF1\0`): EVERY byte string of length `0..=72`, EVERY
/// `file_len: u64`, modality/flags/`saturated_counts` checks,
/// `saturated_counts <= counts_at_cap`, per-record remaining-bytes + `86x` RLE
/// guard, and inductive `pos + remaining == body_bytes` invariant.
#[kani::proof]
fn proof_profile_header_and_record_no_panic_and_alloc_bounds() {
    // 1. Valid built `.prof.bin` header and record (with `n_pos == seq_len`) are accepted;
    //    `n_pos == seq_len + 1`, reserved byte 11 non-zero, and modality 3 are rejected.
    let vk: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&vk));
    let vmod: u8 = kani::any();
    kani::assume(vmod <= 2);
    let mut valid_head = [0u8; PROF_HEADER_LEN];
    valid_head[0..8].copy_from_slice(MAGIC_PROF1);
    valid_head[8] = vk as u8;
    valid_head[9] = vmod;
    valid_head[12..16].copy_from_slice(&3u32.to_le_bytes());
    valid_head[16..24].copy_from_slice(&1u64.to_le_bytes());
    valid_head[24..32].copy_from_slice(&86u64.to_le_bytes());
    let vfile_len = (PROF_HEADER_LEN as u64) + PROF_MIN_RECORD_BYTES + 1;
    assert!(parse_profile_header(&valid_head, vfile_len).is_ok());

    let mut bad_mod = valid_head;
    bad_mod[9] = 3;
    assert_eq!(
        parse_profile_header(&bad_mod, vfile_len),
        Err(HeaderError::InvalidModality)
    );
    let mut bad_res = valid_head;
    bad_res[11] = 1;
    assert_eq!(
        parse_profile_header(&bad_res, vfile_len),
        Err(HeaderError::NonZeroReserved)
    );

    let len_zero = 0u32.to_le_bytes();
    let mut eq_meta = [0u8; 24];
    eq_meta[0..8].copy_from_slice(&86u64.to_le_bytes());
    eq_meta[8..16].copy_from_slice(&86u64.to_le_bytes());
    eq_meta[16..24].copy_from_slice(&1u64.to_le_bytes());
    let eq_rec = validate_profile_record_header(0, PROF_MIN_RECORD_BYTES + 1, &len_zero, &eq_meta)
        .expect("record with n_pos == seq_len accepted");
    assert_eq!(eq_rec.seq_len, 86);
    assert_eq!(eq_rec.n_pos, 86);

    let mut over_meta = eq_meta;
    over_meta[0..8].copy_from_slice(&85u64.to_le_bytes());
    assert!(
        validate_profile_record_header(0, PROF_MIN_RECORD_BYTES + 1, &len_zero, &over_meta)
            .is_err()
    );

    // 2. Arbitrary symbolic header and record checks.
    let head: [u8; PROF_HEADER_LEN] = kani::any();
    let len: usize = kani::any();
    kani::assume(len <= PROF_HEADER_LEN);
    let file_len: u64 = kani::any();

    if let Ok(h) = parse_profile_header(&head[..len], file_len) {
        assert_eq!(&head[..8], MAGIC_PROF1);
        assert!((MIN_K..=MAX_K).contains(&h.k));
        assert!(head[9] <= 2);
        assert_eq!(head[10] & !VALID_PROF_FLAGS, 0);
        assert_eq!(head[11], 0);
        assert_eq!(len, PROF_HEADER_LEN);
        assert!(file_len >= PROF_HEADER_LEN as u64);
        assert_eq!(h.body_bytes, file_len - PROF_HEADER_LEN as u64);
        assert!((h.n_sequences as u128) * (PROF_MIN_RECORD_BYTES as u128) <= h.body_bytes as u128);
        assert!((h.eager_cap as u64) <= h.n_sequences);
        assert!((h.eager_cap as u64) <= h.body_bytes);
        assert_eq!(h.saturated_flag, h.saturated_counts > 0);
        assert!(h.saturated_counts <= h.total_bases);
        if h.saturated_counts > 0 {
            assert_eq!(h.max_count_observed, MAX_COUNT);
        }
        if h.n_sequences == 0 {
            assert_eq!(h.body_bytes, 0);
            assert_eq!(h.total_bases, 0);
            assert_eq!(h.max_count_observed, 0);
            assert_eq!(h.saturated_counts, 0);
        }

        // Enforce `saturated_counts <= counts_at_cap` against decoded totals.
        let end_remaining: u64 = kani::any();
        let sum_bases: u64 = kani::any();
        let obs_max: u32 = kani::any();
        let counts_at_cap: u64 = kani::any();
        kani::assume(counts_at_cap <= sum_bases);
        if validate_profile_decoded_counts_meta(
            &h,
            end_remaining,
            sum_bases,
            obs_max,
            counts_at_cap,
        )
        .is_ok()
        {
            assert_eq!(end_remaining, 0);
            assert_eq!(sum_bases, h.total_bases);
            assert_eq!(obs_max, h.max_count_observed);
            assert!(h.saturated_counts <= counts_at_cap);
            assert!(counts_at_cap <= h.total_bases);
            if h.saturated_counts > 0 {
                assert!(counts_at_cap >= 1);
                assert_eq!(obs_max, MAX_COUNT);
                assert!(h.saturated_flag);
            }
        }
    }

    let pos: u64 = kani::any();
    let remaining: u64 = kani::any();
    kani::assume(pos.checked_add(remaining) == Some(file_len));
    let len_buf: [u8; 4] = kani::any();
    let len_buf_len: usize = kani::any();
    kani::assume(len_buf_len <= 4);
    let meta_buf: [u8; 24] = kani::any();
    let meta_buf_len: usize = kani::any();
    kani::assume(meta_buf_len <= 24);

    if let Ok(rec) = validate_profile_record_header(
        pos,
        remaining,
        &len_buf[..len_buf_len],
        &meta_buf[..meta_buf_len],
    ) {
        assert!((rec.name_len as u64) <= remaining - PROF_MIN_RECORD_BYTES);
        assert!(
            (rec.payload_len as u64) <= remaining - PROF_MIN_RECORD_BYTES - (rec.name_len as u64)
        );
        assert!(
            (rec.name_len as u64) + (rec.payload_len as u64) + PROF_MIN_RECORD_BYTES <= remaining
        );
        assert!((rec.n_pos as u64) <= rec.seq_len);
        assert!(
            (rec.n_pos as u128)
                <= (rec.payload_len as u128) * (MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE as u128)
        );
        assert_eq!(rec.next_pos.checked_add(rec.next_remaining), Some(file_len));
        assert!(rec.next_remaining < remaining);
    }
}

/// Proves the `MAX_PROFILE_RUN = 256` RLE expansion bound
/// (`decoded_counts <= 86 * payload_bytes`) and overflow/panic freedom:
/// 1. Pre-allocation guard enforces `n_positions <= 86 * payload_len` with no overflow.
/// 2. Inductive decoder step: for ANY byte slice `0..=12`, every accepted entry
///    has `1 <= run <= 256`, consumes `>= 2` bytes (`>= 3` when `run > 128`),
///    and obeys `run <= 86 * consumed_bytes`, preserving
///    `decoded_counts <= 86 * payload_bytes` across every decoded stream.
/// 3. Encoder completeness: for ALL `prev, val: u32` and ALL `run in 1..=256`,
///    encoding obeys `run <= 86 * encoded_len` and round-trips through the decoder.
#[kani::proof]
#[kani::unwind(12)]
fn proof_profile_rle_expansion_bound_and_step() {
    // 1. Pre-allocation guard
    let payload_len: usize = kani::any();
    let n_positions: usize = kani::any();
    if let Ok(init_cap) = validate_decode_profile_runs_guard(payload_len, n_positions) {
        assert!(init_cap <= n_positions);
        assert!(init_cap <= 65_536);
        assert!(
            (n_positions as u128)
                <= (payload_len as u128) * (MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE as u128)
        );
    }

    // 2. Inductive decoder step over arbitrary symbolic bytes
    let raw: [u8; 12] = kani::any();
    let raw_len: usize = kani::any();
    kani::assume(raw_len <= 12);
    let prev_u32: u32 = kani::any();
    let prior_bytes: usize = kani::any();
    let cur_len: usize = kani::any();
    let max_pos: usize = kani::any();
    kani::assume(
        (cur_len as u128)
            <= (prior_bytes as u128) * (MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE as u128),
    );

    let mut local_pos = 0usize;
    if let Ok((_val, run, new_len)) = decode_profile_run_step(
        &raw[..raw_len],
        &mut local_pos,
        prev_u32 as i64,
        cur_len,
        max_pos,
    ) {
        assert!(run >= 1 && run <= MAX_PROFILE_RUN);
        assert!(local_pos >= 2 && local_pos <= raw_len);
        if run > 128 {
            assert!(local_pos >= 3);
        }
        assert!(run <= (local_pos as u64) * MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE);
        assert_eq!(new_len, cur_len + (run as usize));
        assert!(new_len <= max_pos);
        assert!(
            (new_len as u128)
                <= ((prior_bytes as u128) + (local_pos as u128))
                    * (MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE as u128)
        );
    }

    // 3. Encoder completeness and exact single-entry round-trip
    let enc_prev: u32 = kani::any();
    let enc_val: u32 = kani::any();
    let enc_run: u64 = kani::any();
    kani::assume((1..=MAX_PROFILE_RUN).contains(&enc_run));
    let (enc_buf, enc_len) = encode_profile_run_entry(enc_prev, enc_val, enc_run).unwrap();
    assert!(enc_len >= 2 && enc_len <= 7);
    if enc_run > 128 {
        assert!(enc_len >= 3);
    }
    assert!(enc_run <= (enc_len as u64) * MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE);

    let mut dec_pos = 0usize;
    let (dec_val, dec_run, dec_new_len) = decode_profile_run_step(
        &enc_buf[..enc_len],
        &mut dec_pos,
        enc_prev as i64,
        0,
        enc_run as usize,
    )
    .unwrap();
    assert_eq!(dec_val, enc_val);
    assert_eq!(dec_run, enc_run);
    assert_eq!(dec_new_len, enc_run as usize);
    assert_eq!(dec_pos, enc_len);
}

/// `.spss` (`GRMSPS1\0`): EVERY byte string of length `0..=80` (fixed header) +
/// EVERY `0..=8` byte string (`lengths_byte_len` field) + EVERY `file_len: u64`.
/// Proves no panic, no `u64`/`usize` overflow, every allocation bounded by
/// `remaining_bytes`, `[48..80]` digest-slot bounds and re-check validation,
/// and exact trailing-padding file offset and bitmask bounds.
#[kani::proof]
fn proof_spss_header_and_layout_no_panic_and_alloc_bounds() {
    // 1. Valid built `.spss` headers (non-empty with `n_simplitigs == n_kmers`
    //    and empty) + phase-2 layouts are accepted; modality 3 and non-zero
    //    reserved bytes are rejected.
    let vk: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&vk));
    let vmod: u8 = kani::any();
    kani::assume(vmod <= 2);
    let n_kmers = 4u64;
    let n_simplitigs = 4u64;
    let total_bases = n_kmers + ((vk as u64) - 1) * n_simplitigs;
    let packed_len = total_bases.div_ceil(4);
    let lengths_byte_len = n_simplitigs;
    let vfile_len = (SPSS_HEADER_LEN as u64) + 8 + lengths_byte_len + packed_len;

    let mut valid_head = [0u8; SPSS_HEADER_LEN];
    valid_head[0..8].copy_from_slice(MAGIC_SPSS1);
    valid_head[8] = vk as u8;
    valid_head[9] = vmod;
    valid_head[16..24].copy_from_slice(&n_kmers.to_le_bytes());
    valid_head[24..32].copy_from_slice(&n_simplitigs.to_le_bytes());
    valid_head[32..40].copy_from_slice(&total_bases.to_le_bytes());
    let vp1 = parse_spss_header_phase1(&valid_head, vfile_len)
        .expect("valid non-empty spss with n_simplitigs == n_kmers accepted");
    assert!(parse_spss_layout_phase2(&vp1, vfile_len, &lengths_byte_len.to_le_bytes()).is_ok());

    let mut empty_head = [0u8; SPSS_HEADER_LEN];
    empty_head[0..8].copy_from_slice(MAGIC_SPSS1);
    empty_head[8] = vk as u8;
    empty_head[9] = vmod;
    let ep1 = parse_spss_header_phase1(&empty_head, (SPSS_HEADER_LEN as u64) + 8)
        .expect("valid empty spss accepted");
    assert!(
        parse_spss_layout_phase2(&ep1, (SPSS_HEADER_LEN as u64) + 8, &0u64.to_le_bytes()).is_ok()
    );

    let mut bad_mod = valid_head;
    bad_mod[9] = 3;
    assert_eq!(
        parse_spss_header_phase1(&bad_mod, vfile_len),
        Err(HeaderError::InvalidModality)
    );
    let mut bad_res = valid_head;
    bad_res[10] = 1;
    assert_eq!(
        parse_spss_header_phase1(&bad_res, vfile_len),
        Err(HeaderError::NonZeroReserved)
    );

    // 2. Arbitrary symbolic header and layout checks.
    let head: [u8; SPSS_HEADER_LEN] = kani::any();
    let head_len: usize = kani::any();
    kani::assume(head_len <= SPSS_HEADER_LEN);
    let file_len: u64 = kani::any();

    if let Ok(p1) = parse_spss_header_phase1(&head[..head_len], file_len) {
        assert_eq!(&head[..8], MAGIC_SPSS1);
        assert!((MIN_K..=MAX_K).contains(&p1.k));
        assert!(head[9] <= 2);
        assert_eq!(head[10..12], [0u8; 2]);
        if p1.n_kmers == 0 {
            assert_eq!(p1.n_simplitigs, 0);
            assert_eq!(p1.total_bases, 0);
        } else {
            assert!(p1.n_simplitigs >= 1 && p1.n_simplitigs <= p1.n_kmers);
        }
        assert_eq!(
            p1.total_bases,
            p1.n_kmers + (p1.k as u64 - 1) * p1.n_simplitigs
        );
        assert_eq!(head_len, SPSS_HEADER_LEN);
        assert_eq!(SPSS_DIGEST_START, 48);
        assert_eq!(SPSS_DIGEST_END, 80);
        assert_eq!(SPSS_DIGEST_END - SPSS_DIGEST_START, 32);
        assert_eq!(SPSS_DIGEST_END, SPSS_HEADER_LEN);
        assert!(file_len >= (SPSS_HEADER_LEN as u64) + 8);
        let remaining_after_header = file_len - SPSS_HEADER_LEN as u64;

        assert!((p1.name_len as u64) <= remaining_after_header - 8);
        assert!((p1.name_len as u64) <= remaining_after_header);
        assert_eq!(
            p1.len_field_off,
            (SPSS_HEADER_LEN as u64) + (p1.name_len as u64)
        );
        assert!((SPSS_DIGEST_END as u64) <= p1.len_field_off);
        assert_eq!(p1.body_start, p1.len_field_off + 8);
        assert!(p1.body_start <= file_len);
        assert_eq!(p1.body_start + p1.body_remaining, file_len);
        assert!(p1.n_simplitigs + p1.packed_len_u64 <= p1.body_remaining);
        assert!((p1.n_kmers as u128) <= (p1.total_bases as u128));
        assert!((p1.total_bases as u128) <= 4 * (p1.packed_len_u64 as u128));

        let l_len_buf: [u8; 8] = kani::any();
        let l_len_size: usize = kani::any();
        kani::assume(l_len_size <= 8);

        if let Ok(layout) = parse_spss_layout_phase2(&p1, file_len, &l_len_buf[..l_len_size]) {
            if p1.n_simplitigs == 0 {
                assert_eq!(layout.lengths_byte_len, 0);
                assert_eq!(layout.packed_len, 0);
            }
            assert!((layout.lengths_byte_len as u64) <= p1.body_remaining);
            assert!((layout.packed_len as u64) <= p1.body_remaining);
            assert_eq!(
                (layout.lengths_byte_len as u64) + (layout.packed_len as u64),
                p1.body_remaining
            );
            assert!(p1.n_simplitigs <= layout.lengths_byte_len as u64);
            assert_eq!(
                (p1.name_len as u64)
                    + 8
                    + (layout.lengths_byte_len as u64)
                    + (layout.packed_len as u64),
                remaining_after_header
            );
            assert!((SPSS_DIGEST_END as u64) <= layout.lengths_off);
            assert!(layout.lengths_off <= layout.packed_off);
            assert_eq!(layout.packed_off + (layout.packed_len as u64), file_len);

            if let Some((last_off, last_idx, valid_mask)) =
                spss_trailing_padding_mask(p1.total_bases, layout.packed_off, layout.packed_len)
            {
                assert!(last_idx < layout.packed_len);
                assert!(last_off >= layout.packed_off && last_off < file_len);
                assert!(valid_mask == 0x03 || valid_mask == 0x0f || valid_mask == 0x3f);
            } else {
                assert_eq!(p1.total_bases % 4, 0);
            }

            // Verify `[48..80]` digest-slot and file-length re-check mirror.
            let cur_len: u64 = kani::any();
            let expected_digest: [u8; 32] = kani::any();
            let disk_slot: [u8; 32] = kani::any();
            let slot_res =
                validate_spss_digest_slot_and_len(file_len, cur_len, &expected_digest, &disk_slot);
            if let Ok((slot_start, slot_end)) = slot_res {
                assert_eq!(cur_len, file_len);
                assert_eq!(slot_start, SPSS_DIGEST_START as u64);
                assert_eq!(slot_end, SPSS_DIGEST_END as u64);
                assert_eq!(slot_end - slot_start, 32);
                assert!(slot_end <= cur_len);
                assert!(slot_end <= layout.lengths_off);
                assert!(slot_end <= layout.packed_off);
                assert_eq!(disk_slot, expected_digest);
            } else {
                assert!(cur_len != file_len || disk_slot != expected_digest);
            }
        }
    }
}

/// `.spss` single-pass `PackedBaseStream` sequential 64 KiB refill, remaining-length
/// arithmetic, trailing zero-bit padding check on the final hashed byte, `[48..80]`
/// digest-slot non-overlap, and simplitig ULEB128 length accumulation step
/// (`src/kcount/spss.rs:1093-1196`, `src/kcount/spss.rs:1238-1254` at `b69b11dd`).
#[kani::proof]
fn proof_spss_packed_base_stream_and_length_bounds() {
    let total_bases: usize = kani::any();
    let total_bases_u64 = total_bases as u64;
    let packed_len_u64 = total_bases_u64.div_ceil(4);
    let packed_len = packed_len_u64 as usize;
    let packed_off: u64 = kani::any();
    kani::assume(packed_off >= (SPSS_HEADER_LEN as u64) + 8);
    let file_len = match packed_off.checked_add(packed_len_u64) {
        Some(v) => v,
        None => return,
    };

    // Arbitrary valid sequential stream buffer state before `base_at(base_idx)`.
    let buf_start: usize = kani::any();
    let buf_end: usize = kani::any();
    kani::assume(buf_start <= buf_end && buf_end <= packed_len);
    kani::assume(buf_end - buf_start <= SPSS_STREAM_BUF_LEN);
    let prev_hashed = buf_end;
    let init_last_byte: Option<u8> = if prev_hashed == packed_len && packed_len > 0 {
        Some(kani::any())
    } else {
        None
    };

    let mut state = PackedBaseStreamState {
        packed_off,
        packed_len,
        buf_start,
        buf_end,
        hashed_bytes: prev_hashed,
        last_byte: init_last_byte,
    };

    let base_idx: usize = kani::any();
    let byte_val: u8 = kani::any();
    let refill_last_byte: u8 = kani::any();
    let byte_idx = base_idx >> 2;
    let step_res = state.step_base_at(base_idx, byte_val, refill_last_byte);

    match step_res {
        Ok(acc) => {
            assert!(byte_idx < packed_len);
            assert!(state.buf_start < state.buf_end);
            assert_eq!(state.buf_end, state.hashed_bytes);
            assert!(state.hashed_bytes <= packed_len);
            assert!(state.buf_end - state.buf_start <= SPSS_STREAM_BUF_LEN);
            assert_eq!(acc.remaining_after, packed_len - state.hashed_bytes);
            assert!(acc.buf_index < SPSS_STREAM_BUF_LEN);
            assert!(acc.buf_index < state.buf_end - state.buf_start);
            assert_eq!(state.buf_start + acc.buf_index, byte_idx);
            assert!(acc.bit_shift <= 6);
            assert!(acc.base_code <= 3);

            if let Some((read_off, take)) = acc.refill {
                assert_eq!(byte_idx, prev_hashed);
                assert_eq!(take, (packed_len - prev_hashed).min(SPSS_STREAM_BUF_LEN));
                assert!(take >= 1 && take <= SPSS_STREAM_BUF_LEN);
                assert_eq!(state.hashed_bytes, prev_hashed + take);
                assert_eq!(acc.remaining_after + take, packed_len - prev_hashed);
                assert!(read_off >= packed_off);
                assert!(read_off >= SPSS_DIGEST_END as u64);
                assert!(read_off + (take as u64) <= file_len);
                if state.buf_end == packed_len {
                    assert_eq!(state.last_byte, Some(refill_last_byte));
                } else {
                    assert_eq!(state.last_byte, None);
                }
            } else {
                assert_eq!(state.hashed_bytes, prev_hashed);
                assert!(byte_idx >= buf_start && byte_idx < buf_end);
            }
        }
        Err(HeaderError::OutOfRange) => {
            assert!(byte_idx >= packed_len);
        }
        Err(HeaderError::InconsistentMetadata) => {
            assert!((byte_idx >= buf_end && byte_idx != prev_hashed) || byte_idx < buf_start);
        }
        Err(_) => unreachable!(),
    }

    // Verify `PackedBaseStream::finish` trailing-padding zero-bit enforcement
    // on the exact final hashed byte.
    let finish_res = state.finish(total_bases_u64);
    if finish_res.is_ok() {
        assert_eq!(state.hashed_bytes, packed_len);
        let rem_bases = (total_bases_u64 % 4) as u32;
        if rem_bases != 0 && packed_len > 0 {
            let last = state.last_byte.unwrap();
            let valid_mask = (1u8 << (rem_bases * 2)) - 1;
            assert_eq!(last & !valid_mask, 0);
        }
    } else if state.hashed_bytes == packed_len {
        let rem_bases = (total_bases_u64 % 4) as u32;
        assert!(rem_bases != 0 && packed_len > 0);
        if let Some(last) = state.last_byte {
            let valid_mask = (1u8 << (rem_bases * 2)) - 1;
            assert_ne!(last & !valid_mask, 0);
        }
    }

    // Simplitig ULEB128 length step (`open_spss_stream_from_file`) preserves
    // `base_off + j < total_bases` for every base in the decoded simplitig,
    // accepts the exact last simplitig (`sum_bases + (extra + k) == total_bases`),
    // and rejects exceeding `total_bases`.
    assert_eq!(
        validate_spss_simplitig_len_step(31, 5, 100, 136),
        Ok((36, 136))
    );
    assert!(validate_spss_simplitig_len_step(31, 6, 100, 136).is_err());

    let k: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&k));
    let extra: u64 = kani::any();
    let sum_bases: u64 = kani::any();
    kani::assume(sum_bases <= total_bases_u64);
    let rem_bases = total_bases_u64 - sum_bases;
    if rem_bases >= k as u64 {
        let exact_extra = rem_bases - (k as u64);
        assert_eq!(
            validate_spss_simplitig_len_step(k, exact_extra, sum_bases, total_bases_u64),
            Ok(((exact_extra as usize) + k, total_bases_u64))
        );
        if let Some(over_extra) = exact_extra.checked_add(1) {
            assert!(
                validate_spss_simplitig_len_step(k, over_extra, sum_bases, total_bases_u64)
                    .is_err()
            );
        }
    }
    if let Ok((slen, new_sum)) =
        validate_spss_simplitig_len_step(k, extra, sum_bases, total_bases_u64)
    {
        assert!(slen >= k);
        assert_eq!(new_sum, sum_bases + (slen as u64));
        assert!(new_sum <= total_bases_u64);
        let j: usize = kani::any();
        kani::assume(j < slen);
        let base_idx = (sum_bases as usize) + j;
        assert!(base_idx < total_bases);
        assert!((base_idx >> 2) < packed_len);
    }
}

/// `.spss` `write_spss_from_mixed` and `validate_v1_bucket_keys` key-width,
/// strictly ascending order, bucket membership, `< 4^k`, and even-`k`
/// palindrome canonicity (`x <= rc`, NOT `x < rc`) checks
/// (`src/kcount/spss.rs:547-583`, `src/kcount/spss.rs:604-641` at `b69b11dd`).
#[kani::proof]
fn proof_spss_write_key_width_range_and_palindrome() {
    let k: usize = kani::any();
    let width_bytes: usize = kani::any();
    let mixed: u128 = kani::any();
    let raw: u128 = kani::any();
    let expected_bucket: Option<usize> = kani::any();
    let prev_mixed: Option<u128> = kani::any();

    if let Ok(()) = validate_spss_write_key(k, width_bytes, mixed, raw, expected_bucket, prev_mixed)
    {
        assert!((MIN_K..=MAX_K).contains(&k));
        let want_width = if k <= MAX_K_U64 { 8 } else { 16 };
        assert_eq!(width_bytes, want_width);
        let mask = if 2 * k == 128 {
            u128::MAX
        } else {
            (1u128 << (2 * k)) - 1
        };
        assert!(mixed <= mask);
        assert!(raw <= mask);
        if let Some(p) = prev_mixed {
            assert!(mixed > p);
        }
        if let Some(b) = expected_bucket {
            assert!(b < BUCKETS);
            let got = if k <= MAX_K_U64 {
                bucket_of_u64(mixed as u64, k, BUCKET_BITS)
            } else {
                bucket_of_u128(mixed, k, BUCKET_BITS)
            };
            assert_eq!(got, b);
        }
        let rc = if k <= MAX_K_U64 {
            reverse_complement_u64(raw as u64, k) as u128
        } else {
            reverse_complement_u128(raw, k)
        };
        assert!(raw <= rc);
    }

    // For every valid k, verify exact width rejection, < 4^k rejection,
    // bucket membership, strictly ascending order, and even-k palindrome
    // acceptance (`raw == rc` succeeds).
    let vk: usize = kani::any();
    kani::assume((MIN_K..=MAX_K).contains(&vk));
    let want_width = if vk <= MAX_K_U64 { 8 } else { 16 };
    let wrong_width = if vk <= MAX_K_U64 { 16 } else { 8 };
    assert_eq!(
        validate_spss_write_key_width(vk, want_width),
        Ok(want_width)
    );
    assert_eq!(
        validate_spss_write_key_width(vk, wrong_width),
        Err(HeaderError::KeyWidthMismatch)
    );

    let mask = if 2 * vk == 128 {
        u128::MAX
    } else {
        (1u128 << (2 * vk)) - 1
    };
    let vm = kani::any::<u128>() & mask;
    let vr = kani::any::<u128>() & mask;
    let vrc = if vk <= MAX_K_U64 {
        reverse_complement_u64(vr as u64, vk) as u128
    } else {
        reverse_complement_u128(vr, vk)
    };
    if vr == vrc {
        // Palindrome (only possible for even k): must be accepted (`x <= rc`).
        assert_eq!(
            validate_spss_write_key(vk, want_width, vm, vr, None, None),
            Ok(())
        );
    } else if vr < vrc {
        assert_eq!(
            validate_spss_write_key(vk, want_width, vm, vr, None, None),
            Ok(())
        );
    } else {
        assert_eq!(
            validate_spss_write_key(vk, want_width, vm, vr, None, None),
            Err(HeaderError::InconsistentMetadata)
        );
    }

    let canon = vr.min(vrc);
    let true_bucket = if vk <= MAX_K_U64 {
        bucket_of_u64(vm as u64, vk, BUCKET_BITS)
    } else {
        bucket_of_u128(vm, vk, BUCKET_BITS)
    };
    assert_eq!(
        validate_spss_write_key(vk, want_width, vm, canon, Some(true_bucket), None),
        Ok(())
    );
    if vm > 0 {
        let prev: u128 = kani::any();
        kani::assume(prev < vm);
        assert_eq!(
            validate_spss_write_key(vk, want_width, vm, canon, Some(true_bucket), Some(prev)),
            Ok(())
        );
    }
    assert_eq!(
        validate_spss_write_key(vk, want_width, vm, canon, Some(true_bucket), Some(vm)),
        Err(HeaderError::InconsistentMetadata)
    );
    if vm < mask {
        let higher: u128 = kani::any();
        kani::assume(higher > vm);
        assert_eq!(
            validate_spss_write_key(vk, want_width, vm, canon, Some(true_bucket), Some(higher)),
            Err(HeaderError::InconsistentMetadata)
        );
    }
    let wrong_bucket: usize = kani::any();
    kani::assume(wrong_bucket < BUCKETS && wrong_bucket != true_bucket);
    assert_eq!(
        validate_spss_write_key(vk, want_width, vm, canon, Some(wrong_bucket), None),
        Err(HeaderError::InconsistentMetadata)
    );
    let oob_bucket: usize = kani::any();
    kani::assume(oob_bucket >= BUCKETS);
    assert_eq!(
        validate_spss_write_key(vk, want_width, vm, canon, Some(oob_bucket), None),
        Err(HeaderError::OutOfRange)
    );

    if vk < MAX_K {
        let too_big = 1u128 << (2 * vk);
        assert_eq!(
            validate_spss_write_key(vk, want_width, too_big, canon, None, None),
            Err(HeaderError::OutOfRange)
        );
        assert_eq!(
            validate_spss_write_key(vk, want_width, vm, too_big, None, None),
            Err(HeaderError::OutOfRange)
        );
    }
}

// ===========================================================================
// 4. finalize_u32_count & bit-level codecs (zigzag, ULEB128)
// ===========================================================================

/// Proves the exact specification of `finalize_u32_count`
/// (`src/kcount/superkmer.rs:1618-1628`) over ALL `2^64` values of `raw: u64`
/// and both values of `allow_saturation: bool`.
#[kani::proof]
fn proof_finalize_u32_count_exact_spec() {
    let raw: u64 = kani::any();

    match finalize_u32_count(raw, false) {
        Ok((c, sat)) => {
            assert!(raw <= u32::MAX as u64);
            assert_eq!(c as u64, raw);
            assert!(!sat);
        }
        Err(HeaderError::SaturationRefused) => {
            assert!(raw > u32::MAX as u64);
        }
        Err(_) => unreachable!(),
    }

    match finalize_u32_count(raw, true) {
        Ok((c, sat)) => {
            if raw > u32::MAX as u64 {
                assert_eq!(c, u32::MAX);
                assert!(sat);
            } else {
                assert_eq!(c as u64, raw);
                assert!(!sat);
            }
        }
        Err(_) => unreachable!(),
    }
}

/// Proves `zigzag_encode` / `zigzag_decode` form an overflow-free bijection over
/// the entire `i64` / `u64` domain (`2^64` values, including `i64::MIN`).
#[kani::proof]
fn proof_zigzag_bijection_all_i64_u64() {
    let delta: i64 = kani::any();
    assert_eq!(zigzag_decode(zigzag_encode(delta)), delta);

    let z: u64 = kani::any();
    assert_eq!(zigzag_encode(zigzag_decode(z)), z);
}

/// Proves `put_uleb` / `get_uleb` round-trip over ALL `2^64` values AND that
/// `get_uleb` never panics or shift-overflows on ANY `0..=10` byte input,
/// enforcing continuation bits, the 10th-byte `<= 1` limit, and round-trip
/// consistency for every accepted byte sequence.
#[kani::proof]
#[kani::unwind(12)]
fn proof_uleb128_roundtrip_and_no_panic() {
    let v: u64 = kani::any();
    let (buf, len) = put_uleb_buf(v);
    assert!(len >= 1 && len <= 10);
    let mut pos = 0usize;
    assert_eq!(get_uleb(&buf[..len], &mut pos), Ok(v));
    assert_eq!(pos, len);

    let max_bytes = [0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x01];
    let mut p_max = 0usize;
    assert_eq!(get_uleb(&max_bytes, &mut p_max), Ok(u64::MAX));
    assert_eq!(p_max, 10);

    let ovf_bytes = [0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x02];
    let mut p_ovf = 0usize;
    assert_eq!(get_uleb(&ovf_bytes, &mut p_ovf), Err(HeaderError::Overflow));

    let raw: [u8; 10] = kani::any();
    let raw_len: usize = kani::any();
    kani::assume(raw_len <= 10);
    let mut pos2 = 0usize;
    if let Ok(decoded) = get_uleb(&raw[..raw_len], &mut pos2) {
        assert!(pos2 >= 1 && pos2 <= raw_len);
        assert!(raw[pos2 - 1] < 0x80);
        let mut i = 0usize;
        while i < pos2 - 1 {
            assert!(raw[i] >= 0x80);
            i += 1;
        }
        if pos2 == 10 {
            assert!(raw[9] <= 1);
        }
        let (re_buf, re_len) = put_uleb_buf(decoded);
        let mut pos3 = 0usize;
        assert_eq!(get_uleb(&re_buf[..re_len], &mut pos3), Ok(decoded));
        assert_eq!(pos3, re_len);
        if pos2 == 1 || raw[pos2 - 1] != 0 {
            assert_eq!(re_len, pos2);
            let mut j = 0usize;
            while j < re_len {
                assert_eq!(re_buf[j], raw[j]);
                j += 1;
            }
        }
    }
}
