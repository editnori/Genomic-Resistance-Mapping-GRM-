//! Extracted pure-Rust bit-level kernel mirror synchronized with `main`
//! (`fe8ca8ea`, matching `feat/kcount-3-archive-preflight` `9c5b8e63`):
//! - `src/dna.rs` (`src/dna.rs:17-18`, `src/dna.rs:38-76`, `src/dna.rs:78-126`,
//!   `src/dna.rs:166-173`, `src/dna.rs:184-192`, `src/dna.rs:196-203`,
//!   `src/dna.rs:370-378`)
//! - `src/kcount/key.rs` (`src/kcount/key.rs:13-43`, `src/kcount/key.rs:47-53`,
//!   `src/kcount/key.rs:57-65`, `src/kcount/key.rs:70-150`,
//!   `src/kcount/key.rs:158-166`, `src/kcount/key.rs:169-201`,
//!   `src/kcount/key.rs:203-248`, `src/kcount/key.rs:268-316`,
//!   `src/kcount/key.rs:391-400`, `src/kcount/key.rs:466-475`,
//!   `src/kcount/key.rs:498-506`, `src/kcount/key.rs:509-516`)
//! - `src/kset.rs` (`src/kset.rs:22-23`)

pub const MIN_K: usize = 5;
pub const MAX_K_U64: usize = 32;
pub const MAX_K: usize = 64;

pub const BUCKET_BITS: u32 = 10;
pub const BUCKETS: usize = 1 << BUCKET_BITS;

pub const SPLITMIX64_MUL_1: u64 = 0xbf58_476d_1ce4_e5b9;
pub const SPLITMIX64_MUL_2: u64 = 0x94d0_49bb_1331_11eb;

pub const MIX128_HALF_0: u64 = 0x1059_c9c3_f3a8_0405;
pub const MIX128_HALF_1: u64 = 0xaabe_85ea_b824_763f;
pub const MIX128_HALF_2: u64 = 0x2e61_9c2c_9ca4_828b;
pub const MIX128_HALF_3: u64 = 0x26d4_aafe_538a_10ef;

pub const MIX128_MUL_0: u128 = ((SPLITMIX64_MUL_1 as u128) << 64) | (SPLITMIX64_MUL_2 as u128);
pub const MIX128_MUL_1: u128 = ((MIX128_HALF_0 as u128) << 64) | (MIX128_HALF_1 as u128);
pub const MIX128_MUL_2: u128 = ((MIX128_HALF_2 as u128) << 64) | (MIX128_HALF_3 as u128);

/// Mirrors `reverse_complement_u64` (`src/kcount/key.rs:47-53`).
#[inline]
pub fn reverse_complement_u64(mut x: u64, k: usize) -> u64 {
    debug_assert!((1..=MAX_K_U64).contains(&k));
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4) | ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F);
    x = (!x).swap_bytes();
    x >> (64 - 2 * k as u32)
}

/// Mirrors the SWAR ordering of `dna::KmerSpace::reverse_complement`
/// (`src/dna.rs:166-173`).
#[inline]
pub fn dna_reverse_complement_u64(kmer: u64, k: usize) -> u64 {
    debug_assert!((MIN_K..=MAX_K_U64).contains(&k));
    let bits = 2 * k as u32;
    let x = (!kmer).swap_bytes();
    let x = ((x & 0x0f0f_0f0f_0f0f_0f0f) << 4) | ((x >> 4) & 0x0f0f_0f0f_0f0f_0f0f);
    let x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x >> (64 - bits)
}

/// Base-by-base reference loop matching `ref_rc` in `src/dna.rs:370-378`.
#[inline]
pub fn reverse_complement_u64_slow(kmer: u64, k: usize) -> u64 {
    let mut out = 0u64;
    let mut x = kmer;
    for _ in 0..k {
        out = (out << 2) | (3 - (x & 3));
        x >>= 2;
    }
    out
}

/// Mirrors `reverse_complement_u128` (`src/kcount/key.rs:57-65`).
#[inline]
pub fn reverse_complement_u128(mut x: u128, k: usize) -> u128 {
    debug_assert!((1..=MAX_K).contains(&k));
    x = ((x & 0x3333_3333_3333_3333_3333_3333_3333_3333) << 2)
        | ((x >> 2) & 0x3333_3333_3333_3333_3333_3333_3333_3333);
    x = ((x & 0x0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F) << 4)
        | ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F);
    x = (!x).swap_bytes();
    x >> (128 - 2 * k as u32)
}

/// Base-by-base 128-bit reference loop extending `ref_rc` (`src/dna.rs:370-378`).
#[inline]
pub fn reverse_complement_u128_slow(kmer: u128, k: usize) -> u128 {
    let mut out = 0u128;
    let mut x = kmer;
    for _ in 0..k {
        out = (out << 2) | (3 - (x & 3));
        x >>= 2;
    }
    out
}

/// Mirrors `undo_xorshift` (`src/dna.rs:184-192`).
#[inline]
pub fn undo_xorshift_u64(y: u64, s: u32, bits: u32) -> u64 {
    let mut x = y;
    let mut covered = s;
    while covered < bits {
        x = y ^ (x >> s);
        covered += s;
    }
    x
}

/// Mirrors `inverse_mod_2_64` (`src/dna.rs:196-203`).
#[inline]
pub fn inverse_mod_2_64(a: u64) -> u64 {
    debug_assert!(a & 1 == 1);
    let mut inv = a;
    for _ in 0..6 {
        inv = inv.wrapping_mul(2u64.wrapping_sub(a.wrapping_mul(inv)));
    }
    inv
}

/// Mirrors `undo_xorshift_u128` (`src/kcount/key.rs:498-506`).
#[inline]
pub fn undo_xorshift_u128(y: u128, s: u32, bits: u32) -> u128 {
    let mut x = y;
    let mut covered = s;
    while covered < bits {
        x = y ^ (x >> s);
        covered += s;
    }
    x
}

/// Mirrors `inverse_mod_2_128` (`src/kcount/key.rs:509-516`).
#[inline]
pub fn inverse_mod_2_128(a: u128) -> u128 {
    debug_assert!(a & 1 == 1);
    let mut inv = a;
    for _ in 0..7 {
        inv = inv.wrapping_mul(2u128.wrapping_sub(a.wrapping_mul(inv)));
    }
    inv
}

/// Shift and mask metadata mirror of `dna::KmerSpace::new` (`src/dna.rs:48-76`),
/// factored out so Kani verifies all shift and mask arithmetic without invoking
/// Newton multiplication inversion.
#[inline]
pub fn k64_bits_mask_shifts(k: usize) -> (u32, u64, [u32; 3]) {
    assert!((MIN_K..=MAX_K_U64).contains(&k));
    let bits = 2 * k as u32;
    let mask = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let scale = |s: u32| (s * bits / 64).max(1);
    (bits, mask, [scale(30), scale(27), scale(31)])
}

/// Shift and mask metadata mirror of `KmerSpace128::new` (`src/kcount/key.rs:169-201`).
#[inline]
pub fn k128_bits_mask_shifts(k: usize) -> (u32, u128, [u32; 4]) {
    assert!((MIN_K..=MAX_K).contains(&k));
    let bits = 2 * k as u32;
    let mask = if bits == 128 {
        u128::MAX
    } else {
        (1u128 << bits) - 1
    };
    let scale = |s: u32| (s * bits / 128).max(1);
    (bits, mask, [scale(59), scale(53), scale(61), scale(47)])
}

/// Pure-Rust mirror of `dna::KmerSpace` + `KmerSpace64`
/// (`src/dna.rs:38-76`, `src/dna.rs:78-126`, `src/dna.rs:166-173`,
/// `src/kcount/key.rs:70-150`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KmerSpace64 {
    pub k: usize,
    bits: u32,
    mask: u64,
    shifts: [u32; 3],
    mul: [u64; 2],
    mul_inv: [u64; 2],
}

impl KmerSpace64 {
    pub fn new(k: usize) -> Self {
        let (bits, mask, shifts) = k64_bits_mask_shifts(k);
        let mul = [(SPLITMIX64_MUL_1 & mask) | 1, (SPLITMIX64_MUL_2 & mask) | 1];
        Self {
            k,
            bits,
            mask,
            shifts,
            mul,
            mul_inv: [
                inverse_mod_2_64(mul[0]) & mask,
                inverse_mod_2_64(mul[1]) & mask,
            ],
        }
    }

    #[inline]
    pub fn bits(&self) -> u32 {
        self.bits
    }

    #[inline]
    pub fn mask(&self) -> u64 {
        self.mask
    }

    #[inline]
    pub fn shifts(&self) -> &[u32; 3] {
        &self.shifts
    }

    #[inline]
    pub fn mul(&self) -> &[u64; 2] {
        &self.mul
    }

    #[inline]
    pub fn mul_inv(&self) -> &[u64; 2] {
        &self.mul_inv
    }

    #[inline]
    pub fn mix(&self, mut x: u64) -> u64 {
        let [s1, s2, s3] = self.shifts;
        x ^= x >> s1;
        x = x.wrapping_mul(self.mul[0]) & self.mask;
        x ^= x >> s2;
        x = x.wrapping_mul(self.mul[1]) & self.mask;
        x ^ (x >> s3)
    }

    #[inline]
    pub fn unmix(&self, mut y: u64) -> u64 {
        let [s1, s2, s3] = self.shifts;
        y = undo_xorshift_u64(y, s3, self.bits);
        y = y.wrapping_mul(self.mul_inv[1]) & self.mask;
        y = undo_xorshift_u64(y, s2, self.bits);
        y = y.wrapping_mul(self.mul_inv[0]) & self.mask;
        undo_xorshift_u64(y, s1, self.bits)
    }

    #[inline]
    pub fn reverse_complement(&self, kmer: u64) -> u64 {
        reverse_complement_u64(kmer, self.k)
    }
}

/// Pure-Rust mirror of `KmerSpace128` (`src/kcount/key.rs:158-166`,
/// `src/kcount/key.rs:169-201`, `src/kcount/key.rs:203-248`,
/// `src/kcount/key.rs:268-316`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KmerSpace128 {
    pub k: usize,
    bits: u32,
    mask: u128,
    low_space: Option<KmerSpace64>,
    shifts: [u32; 4],
    mul: [u128; 3],
    mul_inv: [u128; 3],
}

impl KmerSpace128 {
    pub fn new(k: usize) -> Self {
        let (bits, mask, shifts) = k128_bits_mask_shifts(k);
        let low_space = (k <= MAX_K_U64).then(|| KmerSpace64::new(k));
        let mul = [
            (MIX128_MUL_0 & mask) | 1,
            (MIX128_MUL_1 & mask) | 1,
            (MIX128_MUL_2 & mask) | 1,
        ];
        let mul_inv = [
            inverse_mod_2_128(mul[0]) & mask,
            inverse_mod_2_128(mul[1]) & mask,
            inverse_mod_2_128(mul[2]) & mask,
        ];
        Self {
            k,
            bits,
            mask,
            low_space,
            shifts,
            mul,
            mul_inv,
        }
    }

    #[inline]
    pub fn bits(&self) -> u32 {
        self.bits
    }

    #[inline]
    pub fn mask(&self) -> u128 {
        self.mask
    }

    #[inline]
    pub fn shifts(&self) -> &[u32; 4] {
        &self.shifts
    }

    #[inline]
    pub fn mul(&self) -> &[u128; 3] {
        &self.mul
    }

    #[inline]
    pub fn mul_inv(&self) -> &[u128; 3] {
        &self.mul_inv
    }

    #[inline]
    pub fn mix(&self, mut x: u128) -> u128 {
        if let Some(low) = self.low_space {
            return low.mix(x as u64) as u128;
        }
        let [s1, s2, s3, s4] = self.shifts;
        x &= self.mask;
        x ^= x >> s1;
        x = x.wrapping_mul(self.mul[0]) & self.mask;
        x ^= x >> s2;
        x = x.wrapping_mul(self.mul[1]) & self.mask;
        x ^= x >> s3;
        x = x.wrapping_mul(self.mul[2]) & self.mask;
        x ^ (x >> s4)
    }

    #[inline]
    pub fn unmix(&self, mut y: u128) -> u128 {
        if let Some(low) = self.low_space {
            return low.unmix(y as u64) as u128;
        }
        let [s1, s2, s3, s4] = self.shifts;
        y &= self.mask;
        y = undo_xorshift_u128(y, s4, self.bits);
        y = y.wrapping_mul(self.mul_inv[2]) & self.mask;
        y = undo_xorshift_u128(y, s3, self.bits);
        y = y.wrapping_mul(self.mul_inv[1]) & self.mask;
        y = undo_xorshift_u128(y, s2, self.bits);
        y = y.wrapping_mul(self.mul_inv[0]) & self.mask;
        undo_xorshift_u128(y, s1, self.bits)
    }

    #[inline]
    pub fn reverse_complement(&self, kmer: u128) -> u128 {
        reverse_complement_u128(kmer, self.k)
    }
}

/// Mirrors `<u64 as KmerKey>::bucket_of` (`src/kcount/key.rs:391-394`).
#[inline]
pub fn bucket_of_u64(x: u64, k: usize, bucket_bits: u32) -> usize {
    debug_assert!(bucket_bits >= 1 && bucket_bits <= 2 * k as u32);
    (x >> (2 * k as u32 - bucket_bits)) as usize
}

/// Mirrors `<u64 as KmerKey>::bucket_floor` (`src/kcount/key.rs:397-400`).
#[inline]
pub fn bucket_floor_u64(bucket: usize, k: usize, bucket_bits: u32) -> u64 {
    debug_assert!(bucket_bits >= 1 && bucket_bits <= 2 * k as u32);
    (bucket as u64) << (2 * k as u32 - bucket_bits)
}

/// Mirrors `<u128 as KmerKey>::bucket_of` (`src/kcount/key.rs:466-469`).
#[inline]
pub fn bucket_of_u128(x: u128, k: usize, bucket_bits: u32) -> usize {
    debug_assert!(bucket_bits >= 1 && bucket_bits <= 2 * k as u32);
    (x >> (2 * k as u32 - bucket_bits)) as usize
}

/// Mirrors `<u128 as KmerKey>::bucket_floor` (`src/kcount/key.rs:472-475`).
#[inline]
pub fn bucket_floor_u128(bucket: usize, k: usize, bucket_bits: u32) -> u128 {
    debug_assert!(bucket_bits >= 1 && bucket_bits <= 2 * k as u32);
    (bucket as u128) << (2 * k as u32 - bucket_bits)
}

/// Single rolling-window update step mirroring `dna::KmerSpace::for_each_canonical`
/// (`src/dna.rs:110-124`) and `KmerSpace64::for_each_mixed_in_packed_2bit`
/// (`src/kcount/key.rs:139-148`).
#[inline]
pub fn rolling_step_u64(fwd: u64, rev: u64, base_code: u8, k: usize, mask: u64) -> (u64, u64) {
    debug_assert!(base_code <= 3);
    let shift = 2 * (k - 1);
    let c = base_code as u64;
    let next_fwd = ((fwd << 2) | c) & mask;
    let next_rev = (rev >> 2) | ((3 - c) << shift);
    (next_fwd, next_rev)
}

/// Single rolling-window update step mirroring `KmerSpace128::for_each_canonical`
/// (`src/kcount/key.rs:270-284`) and `KmerSpace128::for_each_mixed_in_packed_2bit`
/// (`src/kcount/key.rs:305-314`).
#[inline]
pub fn rolling_step_u128(
    fwd: u128,
    rev: u128,
    base_code: u8,
    k: usize,
    mask: u128,
) -> (u128, u128) {
    debug_assert!(base_code <= 3);
    let shift = 2 * (k - 1);
    let c = base_code as u128;
    let next_fwd = ((fwd << 2) | c) & mask;
    let next_rev = (rev >> 2) | ((3 - c) << shift);
    (next_fwd, next_rev)
}

/// Packed 2-bit index and shift extraction mirroring `for_each_mixed_in_packed_2bit`
/// (`src/kcount/key.rs:135-142`, `src/kcount/key.rs:301-308`).
#[inline]
pub fn packed_2bit_index_shift(i: usize, packed_byte: u8) -> (usize, usize, u8) {
    let byte_idx = i >> 2;
    let bit_shift = (i & 3) * 2;
    let code = (packed_byte >> bit_shift) & 3;
    (byte_idx, bit_shift, code)
}
