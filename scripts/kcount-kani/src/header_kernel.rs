//! Extracted pure-Rust mirror of checked-header-decoding, RLE-expansion,
//! streaming-index, SPSS key-validation, and count-finalization kernels
//! synchronized with `feat/kcount-3-archive-preflight` (`9c5b8e63`, stacked
//! on `main` `fe8ca8ea`):
//! - `src/kcount/format.rs` (constants and `InputModality::from_byte` at
//!   `src/kcount/format.rs:32-100`, `.grk`, `.ktab`, `.prof.bin` headers,
//!   bucket and decode guards, `min_count` bounds, `MAX_PROFILE_RUN = 256` RLE
//!   expansion cap, `saturated_counts <= counts_at_cap`, zigzag, ULEB128)
//! - `src/kcount/spss.rs` (constants at `src/kcount/spss.rs:46-54`, `.spss`
//!   header and layout phases 1 and 2, `write_spss_from_mixed` /
//!   `validate_v1_bucket_keys` key-width, strictly ascending order, bucket
//!   membership, `< 4^k`, and even-`k` palindrome checks, `[48..80]`
//!   digest-slot bounds, single-pass `PackedBaseStream` sequential refill and
//!   trailing zero-bit padding check, simplitig length step)
//! - `src/kcount/superkmer.rs` (`finalize_u32_count`, `MAX_COUNT = u32::MAX`)
//!
//! To let Kani CBMC verify every branch without heap-allocating formatted
//! `anyhow::Error` strings, `anyhow::Result<T>` is mapped to a zero-allocation
//! `Result<T, HeaderError>` while mirroring the arithmetic operations, bounds
//! checks, slice indices, and `try_from` guards of the live implementation.

use crate::key_kernel::{
    bucket_of_u128, bucket_of_u64, reverse_complement_u128, reverse_complement_u64, BUCKETS,
    BUCKET_BITS, MAX_K, MAX_K_U64, MIN_K,
};

pub const MAGIC_GRKSET: &[u8; 8] = b"GRMKGR1\0";
pub const MAGIC_KTAB: &[u8; 8] = b"GRMKTB1\0";
pub const MAGIC_PROF1: &[u8; 8] = b"GRMPRF1\0";
pub const MAGIC_SPSS1: &[u8; 8] = b"GRMSPS1\0";

pub const MAX_COUNT: u32 = u32::MAX;

pub const FLAG_PRESENCE_ONLY: u8 = 0x01;
pub const FLAG_SATURATED_COUNTS: u8 = 0x02;
pub const VALID_KTAB_FLAGS: u8 = FLAG_PRESENCE_ONLY | FLAG_SATURATED_COUNTS;

pub const FLAG_PROF_SATURATED_COUNTS: u8 = 0x01;
pub const VALID_PROF_FLAGS: u8 = FLAG_PROF_SATURATED_COUNTS;

pub const MAX_PROFILE_RUN: u64 = 256;
pub const MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE: u64 = 86;

pub const COUNT_MODE_ALL_ONE: u8 = 0;
pub const COUNT_MODE_TIERED: u8 = 1;
pub const COUNT_MODE_U16_ESC: u8 = 2;

pub const GRK_HEADER_LEN: usize = 72;
pub const GRK_DIGEST_START: usize = 40;
pub const GRK_DIGEST_END: usize = 72;

pub const KTAB_HEADER_LEN: usize = 80;
pub const KTAB_DIGEST_START: usize = 48;
pub const KTAB_DIGEST_END: usize = 80;

pub const PROF_HEADER_LEN: usize = 72;
pub const PROF_DIGEST_START: usize = 40;
pub const PROF_DIGEST_END: usize = 72;
pub const PROF_MIN_RECORD_BYTES: u64 = 4 + 8 + 8 + 8;

pub const SPSS_HEADER_LEN: usize = 80;
pub const SPSS_DIGEST_START: usize = 48;
pub const SPSS_DIGEST_END: usize = 80;
pub const SPSS_STREAM_BUF_LEN: usize = 64 * 1024;

pub const MAX_EAGER_CAP: usize = 1 << 20;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HeaderError {
    Truncated,
    BadMagic,
    UnsupportedK,
    UnsupportedBucketBits,
    KeyWidthMismatch,
    InvalidModality,
    InvalidFlags,
    NonZeroReserved,
    Overflow,
    InconsistentMetadata,
    OutOfRange,
    SaturationRefused,
    UnknownMode,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InputModality {
    Unknown = 0,
    Assembly = 1,
    Reads = 2,
}

impl InputModality {
    pub fn from_byte(b: u8) -> Result<Self, HeaderError> {
        match b {
            0 => Ok(Self::Unknown),
            1 => Ok(Self::Assembly),
            2 => Ok(Self::Reads),
            _ => Err(HeaderError::InvalidModality),
        }
    }
}

#[inline]
fn read_u32_le(bytes: &[u8]) -> Result<u32, HeaderError> {
    let arr: [u8; 4] = bytes.try_into().map_err(|_| HeaderError::Truncated)?;
    Ok(u32::from_le_bytes(arr))
}

#[inline]
fn read_u64_le(bytes: &[u8]) -> Result<u64, HeaderError> {
    let arr: [u8; 8] = bytes.try_into().map_err(|_| HeaderError::Truncated)?;
    Ok(u64::from_le_bytes(arr))
}

// ---------------------------------------------------------------------------
// 1. GRMKGR1 (.grk) header & bucket table validation
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParsedGrkHeader {
    pub k: usize,
    pub key_width: u8,
    pub modality: InputModality,
    pub n_kmers: u64,
    pub name_len: usize,
    pub table_len: usize,
    pub data_start: u64,
    pub payload_total: u64,
}

/// Mirrors header validation of `parse_grk_parts`
/// (`src/kcount/format.rs:1204-1261`).
pub fn parse_grk_header(head: &[u8], file_len: u64) -> Result<ParsedGrkHeader, HeaderError> {
    if file_len < GRK_HEADER_LEN as u64 || head.len() < GRK_HEADER_LEN {
        return Err(HeaderError::Truncated);
    }
    if &head[..8] != MAGIC_GRKSET {
        return Err(HeaderError::BadMagic);
    }
    let k = head[8] as usize;
    let bucket_bits = head[9] as u32;
    let key_width = head[10];
    let modality = InputModality::from_byte(head[11])?;
    if bucket_bits != BUCKET_BITS {
        return Err(HeaderError::UnsupportedBucketBits);
    }
    if !(MIN_K..=MAX_K).contains(&k) {
        return Err(HeaderError::UnsupportedK);
    }
    let want_width = if k <= MAX_K_U64 { 8 } else { 16 };
    if key_width != want_width {
        return Err(HeaderError::KeyWidthMismatch);
    }
    if head[12..16] != [0u8; 4] || head[28..40] != [0u8; 12] {
        return Err(HeaderError::NonZeroReserved);
    }
    let n_kmers = read_u64_le(&head[16..24])?;
    let name_len_u32 = read_u32_le(&head[24..28])?;

    let table_len = (BUCKETS + 1) * 8 + BUCKETS * 4;
    let data_start = (GRK_HEADER_LEN as u64)
        .checked_add(name_len_u32 as u64)
        .and_then(|v| v.checked_add(table_len as u64))
        .ok_or(HeaderError::Overflow)?;
    if data_start > file_len {
        return Err(HeaderError::Truncated);
    }
    let name_len = usize::try_from(name_len_u32).map_err(|_| HeaderError::Overflow)?;
    let payload_total = file_len - data_start;

    Ok(ParsedGrkHeader {
        k,
        key_width,
        modality,
        n_kmers,
        name_len,
        table_len,
        data_start,
        payload_total,
    })
}

/// Mirrors the per-bucket validation step of `parse_grk_parts`
/// (`src/kcount/format.rs:1291-1327`).
pub fn validate_grk_bucket_step(
    off_b: u64,
    off_next: u64,
    count: u32,
    sum_counts: u64,
) -> Result<(u64, u64), HeaderError> {
    let plen = off_next
        .checked_sub(off_b)
        .ok_or(HeaderError::InconsistentMetadata)?;
    let c = count as u64;
    if c == 0 {
        if plen != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
    } else {
        let min_plen = 1u64
            .checked_add(c.div_ceil(8))
            .ok_or(HeaderError::Overflow)?;
        if plen < min_plen {
            return Err(HeaderError::Truncated);
        }
    }
    let new_sum = sum_counts.checked_add(c).ok_or(HeaderError::Overflow)?;
    Ok((plen, new_sum))
}

/// Mirrors checked bucket read slice math in `GrKsetReader::read_verified_key_bucket`
/// and `GrKsetReader::read_bucket` (`src/kcount/format.rs:1458-1503`).
pub fn validate_grk_read_bucket(
    bucket: usize,
    data_start: u64,
    start: u64,
    end: u64,
) -> Result<(usize, u64), HeaderError> {
    if bucket >= BUCKETS {
        return Err(HeaderError::OutOfRange);
    }
    let span = end
        .checked_sub(start)
        .ok_or(HeaderError::InconsistentMetadata)?;
    let len = usize::try_from(span).map_err(|_| HeaderError::Overflow)?;
    let offset = data_start.checked_add(start).ok_or(HeaderError::Overflow)?;
    Ok((len, offset))
}

// ---------------------------------------------------------------------------
// 2. GRMKTB1 (.ktab) header, section & decoded-count checks
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParsedKtabHeader {
    pub k: usize,
    pub key_width: u8,
    pub modality: InputModality,
    pub presence_only: bool,
    pub saturated_flag: bool,
    pub min_count: u32,
    pub max_count_observed: u32,
    pub n_kmers: u64,
    pub saturated_counts: u64,
    pub name_len: usize,
    pub table_len: usize,
    pub key_data_start: u64,
}

/// Mirrors header validation of `parse_ktab_parts`
/// (`src/kcount/format.rs:1596-1706`).
pub fn parse_ktab_header(head: &[u8], file_len: u64) -> Result<ParsedKtabHeader, HeaderError> {
    if file_len < KTAB_HEADER_LEN as u64 || head.len() < KTAB_HEADER_LEN {
        return Err(HeaderError::Truncated);
    }
    if &head[..8] != MAGIC_KTAB {
        return Err(HeaderError::BadMagic);
    }
    let k = head[8] as usize;
    let bucket_bits = head[9] as u32;
    let key_width = head[10];
    let flags = head[11];
    let modality = InputModality::from_byte(head[12])?;
    if bucket_bits != BUCKET_BITS {
        return Err(HeaderError::UnsupportedBucketBits);
    }
    if !(MIN_K..=MAX_K).contains(&k) {
        return Err(HeaderError::UnsupportedK);
    }
    let want_width = if k <= MAX_K_U64 { 8 } else { 16 };
    if key_width != want_width {
        return Err(HeaderError::KeyWidthMismatch);
    }
    if (flags & !VALID_KTAB_FLAGS) != 0 {
        return Err(HeaderError::InvalidFlags);
    }
    if head[13..16] != [0u8; 3] || head[44..48] != [0u8; 4] {
        return Err(HeaderError::NonZeroReserved);
    }
    let presence_only = (flags & FLAG_PRESENCE_ONLY) != 0;
    let saturated_flag = (flags & FLAG_SATURATED_COUNTS) != 0;
    let min_count = read_u32_le(&head[16..20])?;
    let max_count_observed = read_u32_le(&head[20..24])?;
    let n_kmers = read_u64_le(&head[24..32])?;
    let saturated_counts = read_u64_le(&head[32..40])?;
    let name_len_u32 = read_u32_le(&head[40..44])?;

    if saturated_flag != (saturated_counts > 0) {
        return Err(HeaderError::InconsistentMetadata);
    }
    if saturated_counts > n_kmers {
        return Err(HeaderError::InconsistentMetadata);
    }
    if presence_only && (saturated_counts != 0 || max_count_observed > 1) {
        return Err(HeaderError::InconsistentMetadata);
    }
    if saturated_counts > 0 && max_count_observed != MAX_COUNT {
        return Err(HeaderError::InconsistentMetadata);
    }
    if n_kmers == 0 {
        if max_count_observed != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
    } else if min_count > max_count_observed {
        return Err(HeaderError::InconsistentMetadata);
    }

    let table_len = 2 * (BUCKETS + 1) * 8 + BUCKETS * 4;
    let key_data_start = (KTAB_HEADER_LEN as u64)
        .checked_add(name_len_u32 as u64)
        .and_then(|v| v.checked_add(table_len as u64))
        .ok_or(HeaderError::Overflow)?;
    if key_data_start > file_len {
        return Err(HeaderError::Truncated);
    }
    let name_len = usize::try_from(name_len_u32).map_err(|_| HeaderError::Overflow)?;

    Ok(ParsedKtabHeader {
        k,
        key_width,
        modality,
        presence_only,
        saturated_flag,
        min_count,
        max_count_observed,
        n_kmers,
        saturated_counts,
        name_len,
        table_len,
        key_data_start,
    })
}

/// Mirrors decoded count-summary validation from `KtabReader::read_all`
/// (`src/kcount/format.rs:2113-2131`), `KtabReader::read_bucket`
/// (`src/kcount/format.rs:2080-2089`), and `write_ktab_from_buckets`
/// (`src/kcount/format.rs:965-1007`), enforcing `min_count <= observed_min`
/// when `n_kmers > 0`, `observed_max == max_count_observed`, and
/// `saturated_counts <= counts_at_cap`.
pub fn validate_ktab_decoded_counts_meta(
    h: &ParsedKtabHeader,
    observed_min: u32,
    observed_max: u32,
    counts_at_cap: u64,
) -> Result<(), HeaderError> {
    if counts_at_cap > h.n_kmers {
        return Err(HeaderError::InconsistentMetadata);
    }
    if h.n_kmers > 0 && (observed_min > observed_max || h.min_count > observed_min) {
        return Err(HeaderError::InconsistentMetadata);
    }
    if observed_max != h.max_count_observed {
        return Err(HeaderError::InconsistentMetadata);
    }
    if h.saturated_counts > counts_at_cap {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok(())
}

/// Mirrors section-length validation of `parse_ktab_parts`
/// (`src/kcount/format.rs:1743-1755`).
pub fn validate_ktab_sections(
    file_len: u64,
    key_data_start: u64,
    presence_only: bool,
    key_off_0: u64,
    key_data_len: u64,
    count_off_0: u64,
    count_data_len: u64,
) -> Result<u64, HeaderError> {
    let count_data_start = key_data_start
        .checked_add(key_data_len)
        .ok_or(HeaderError::Overflow)?;
    if key_off_0 != 0
        || count_off_0 != 0
        || (presence_only && count_data_len != 0)
        || count_data_start.checked_add(count_data_len) != Some(file_len)
    {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok(count_data_start)
}

/// Mirrors the per-bucket validation step of `parse_ktab_parts`
/// (`src/kcount/format.rs:1757-1803`).
pub fn validate_ktab_bucket_step(
    koff_b: u64,
    koff_next: u64,
    coff_b: u64,
    coff_next: u64,
    count: u32,
    presence_only: bool,
    sum_counts: u64,
) -> Result<(u64, u64, u64), HeaderError> {
    let klen = koff_next
        .checked_sub(koff_b)
        .ok_or(HeaderError::InconsistentMetadata)?;
    let clen = coff_next
        .checked_sub(coff_b)
        .ok_or(HeaderError::InconsistentMetadata)?;
    let c = count as u64;
    if c == 0 {
        if klen != 0 || clen != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
    } else {
        let min_klen = 1u64
            .checked_add(c.div_ceil(8))
            .ok_or(HeaderError::Overflow)?;
        if klen < min_klen {
            return Err(HeaderError::Truncated);
        }
        if presence_only {
            if clen != 0 {
                return Err(HeaderError::InconsistentMetadata);
            }
        } else if clen < 1 {
            return Err(HeaderError::Truncated);
        }
    }
    let new_sum = sum_counts.checked_add(c).ok_or(HeaderError::Overflow)?;
    Ok((klen, clen, new_sum))
}

/// Mirrors pre-allocation bounds checks of `decode_bucket_keys`
/// (`src/kcount/format.rs:534-564`).
pub fn validate_decode_bucket_keys_guard(
    k: usize,
    bucket: usize,
    count: u32,
    payload_len: usize,
    first_byte: u8,
) -> Result<u32, HeaderError> {
    if !(MIN_K..=MAX_K).contains(&k) {
        return Err(HeaderError::UnsupportedK);
    }
    if bucket >= BUCKETS {
        return Err(HeaderError::OutOfRange);
    }
    if count == 0 {
        if payload_len != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
        return Ok(0);
    }
    if payload_len == 0 {
        return Err(HeaderError::Truncated);
    }
    let low_bits = 2 * k as u32 - BUCKET_BITS;
    let r = first_byte as u32;
    if r > low_bits {
        return Err(HeaderError::OutOfRange);
    }
    let min_bits = (count as u128)
        .checked_mul((r + 1) as u128)
        .ok_or(HeaderError::Overflow)?;
    let avail_bits = ((payload_len - 1) as u128)
        .checked_mul(8)
        .ok_or(HeaderError::Overflow)?;
    if min_bits > avail_bits {
        return Err(HeaderError::Truncated);
    }
    Ok(r)
}

/// Mirrors pre-allocation bounds checks of `decode_bucket_counts`
/// (`src/kcount/format.rs:664-775`).
pub fn validate_decode_bucket_counts_guard(
    n: u32,
    presence_only: bool,
    bytes_len: usize,
    mode: u8,
) -> Result<usize, HeaderError> {
    if n == 0 {
        if bytes_len != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
        return Ok(0);
    }
    let n_usize = usize::try_from(n).map_err(|_| HeaderError::Overflow)?;
    if presence_only {
        if bytes_len != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
        return Ok(n_usize);
    }
    if bytes_len == 0 {
        return Err(HeaderError::Truncated);
    }
    let payload_len = bytes_len - 1;
    match mode {
        COUNT_MODE_ALL_ONE => {
            if bytes_len != 1 {
                return Err(HeaderError::InconsistentMetadata);
            }
            Ok(n_usize)
        }
        COUNT_MODE_TIERED => {
            if payload_len < n_usize {
                return Err(HeaderError::Truncated);
            }
            Ok(n_usize)
        }
        COUNT_MODE_U16_ESC => {
            let min_bytes = (n as u64).checked_mul(2).ok_or(HeaderError::Overflow)?;
            if (payload_len as u64) < min_bytes {
                return Err(HeaderError::Truncated);
            }
            Ok(n_usize)
        }
        _ => Err(HeaderError::UnknownMode),
    }
}

// ---------------------------------------------------------------------------
// 3. GRMPRF1 (.prof.bin) header, record & RLE guards
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParsedProfileHeader {
    pub k: usize,
    pub modality: InputModality,
    pub saturated_flag: bool,
    pub max_count_observed: u32,
    pub n_sequences: u64,
    pub total_bases: u64,
    pub saturated_counts: u64,
    pub body_bytes: u64,
    pub eager_cap: usize,
}

/// Mirrors `parse_profile_header_bytes` / `parse_profile_header`
/// (`src/kcount/format.rs:2802-2889`) plus `read_profiles_verified` eager
/// reserve calculation (`src/kcount/format.rs:3018-3022`).
pub fn parse_profile_header(
    head: &[u8],
    file_len: u64,
) -> Result<ParsedProfileHeader, HeaderError> {
    if file_len < PROF_HEADER_LEN as u64 || head.len() < PROF_HEADER_LEN {
        return Err(HeaderError::Truncated);
    }
    if &head[..8] != MAGIC_PROF1 {
        return Err(HeaderError::BadMagic);
    }
    let k = head[8] as usize;
    if !(MIN_K..=MAX_K).contains(&k) {
        return Err(HeaderError::UnsupportedK);
    }
    let modality = InputModality::from_byte(head[9])?;
    let flags = head[10];
    if (flags & !VALID_PROF_FLAGS) != 0 {
        return Err(HeaderError::InvalidFlags);
    }
    if head[11] != 0 {
        return Err(HeaderError::NonZeroReserved);
    }
    let saturated_flag = (flags & FLAG_PROF_SATURATED_COUNTS) != 0;
    let max_count_observed = read_u32_le(&head[12..16])?;
    let n_sequences = read_u64_le(&head[16..24])?;
    let total_bases = read_u64_le(&head[24..32])?;
    let saturated_counts = read_u64_le(&head[32..40])?;

    if saturated_flag != (saturated_counts > 0) {
        return Err(HeaderError::InconsistentMetadata);
    }
    if saturated_counts > total_bases {
        return Err(HeaderError::InconsistentMetadata);
    }
    if saturated_counts > 0 && max_count_observed != MAX_COUNT {
        return Err(HeaderError::InconsistentMetadata);
    }

    let body_bytes = file_len - PROF_HEADER_LEN as u64;
    let max_possible_seqs = body_bytes / PROF_MIN_RECORD_BYTES;
    if n_sequences > max_possible_seqs {
        return Err(HeaderError::Truncated);
    }
    if n_sequences == 0
        && (body_bytes != 0 || total_bases != 0 || max_count_observed != 0 || saturated_counts != 0)
    {
        return Err(HeaderError::InconsistentMetadata);
    }
    let n_seq = usize::try_from(n_sequences).map_err(|_| HeaderError::Overflow)?;
    let eager_cap = n_seq.min(4096);

    Ok(ParsedProfileHeader {
        k,
        modality,
        saturated_flag,
        max_count_observed,
        n_sequences,
        total_bases,
        saturated_counts,
        body_bytes,
        eager_cap,
    })
}

/// Mirrors post-decode summary validation from `read_profiles_verified`
/// (`src/kcount/format.rs:3110-3132`), enforcing `saturated_counts <= counts_at_cap`.
pub fn validate_profile_decoded_counts_meta(
    h: &ParsedProfileHeader,
    remaining: u64,
    sum_bases: u64,
    obs_max: u32,
    counts_at_cap: u64,
) -> Result<(), HeaderError> {
    if remaining != 0 {
        return Err(HeaderError::InconsistentMetadata);
    }
    if sum_bases != h.total_bases {
        return Err(HeaderError::InconsistentMetadata);
    }
    if obs_max != h.max_count_observed {
        return Err(HeaderError::InconsistentMetadata);
    }
    if h.saturated_counts > counts_at_cap {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParsedProfileRecordHeader {
    pub name_len: usize,
    pub seq_len: u64,
    pub n_pos: usize,
    pub payload_len: usize,
    pub next_pos: u64,
    pub next_remaining: u64,
}

/// Mirrors per-record header bounds checks from `read_profiles_verified`
/// (`src/kcount/format.rs:3030-3091`), including the
/// `MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE` (86) RLE expansion cap enforced
/// before allocating `payload`.
pub fn validate_profile_record_header(
    mut pos: u64,
    mut remaining: u64,
    len_buf: &[u8],
    meta_buf: &[u8],
) -> Result<ParsedProfileRecordHeader, HeaderError> {
    if remaining < PROF_MIN_RECORD_BYTES || len_buf.len() < 4 || meta_buf.len() < 24 {
        return Err(HeaderError::Truncated);
    }
    pos += 4;
    remaining -= 4;
    let name_len_u32 = read_u32_le(&len_buf[..4])?;
    let name_len_u64 = name_len_u32 as u64;
    if name_len_u64 > remaining - 24 {
        return Err(HeaderError::Truncated);
    }
    let name_len = usize::try_from(name_len_u32).map_err(|_| HeaderError::Overflow)?;
    pos += name_len_u64;
    remaining -= name_len_u64;

    pos += 24;
    remaining -= 24;
    let seq_len = read_u64_le(&meta_buf[0..8])?;
    let n_pos_u64 = read_u64_le(&meta_buf[8..16])?;
    let payload_len_u64 = read_u64_le(&meta_buf[16..24])?;
    if payload_len_u64 > remaining {
        return Err(HeaderError::Truncated);
    }
    if n_pos_u64 > seq_len {
        return Err(HeaderError::InconsistentMetadata);
    }
    let max_positions = payload_len_u64
        .checked_mul(MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE)
        .ok_or(HeaderError::Overflow)?;
    if n_pos_u64 > max_positions {
        return Err(HeaderError::InconsistentMetadata);
    }
    let n_pos = usize::try_from(n_pos_u64).map_err(|_| HeaderError::Overflow)?;
    let payload_len = usize::try_from(payload_len_u64).map_err(|_| HeaderError::Overflow)?;
    pos += payload_len_u64;
    remaining -= payload_len_u64;

    Ok(ParsedProfileRecordHeader {
        name_len,
        seq_len,
        n_pos,
        payload_len,
        next_pos: pos,
        next_remaining: remaining,
    })
}

/// Mirrors the pre-allocation guard of `decode_profile_runs`
/// (`src/kcount/format.rs:2642-2662`).
pub fn validate_decode_profile_runs_guard(
    payload_len: usize,
    n_positions: usize,
) -> Result<usize, HeaderError> {
    if n_positions == 0 {
        if payload_len != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
        return Ok(0);
    }
    if payload_len == 0 {
        return Err(HeaderError::Truncated);
    }
    let max_positions = (payload_len as u64)
        .checked_mul(MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE)
        .ok_or(HeaderError::Overflow)?;
    if (n_positions as u64) > max_positions {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok(n_positions.min(65_536))
}

/// Mirrors the single-entry decoder step of `decode_profile_runs`
/// (`src/kcount/format.rs:2668-2694`).
pub fn decode_profile_run_step(
    bytes: &[u8],
    pos: &mut usize,
    prev: i64,
    cur_len: usize,
    n_positions: usize,
) -> Result<(u32, u64, usize), HeaderError> {
    let delta = zigzag_decode(get_uleb(bytes, pos)?);
    let run = get_uleb(bytes, pos)?
        .checked_add(1)
        .ok_or(HeaderError::Overflow)?;
    if run > MAX_PROFILE_RUN {
        return Err(HeaderError::OutOfRange);
    }
    let val = prev
        .checked_add(delta)
        .and_then(|v| u32::try_from(v).ok())
        .ok_or(HeaderError::OutOfRange)?;
    let run_usize = usize::try_from(run).map_err(|_| HeaderError::Overflow)?;
    let new_len = cur_len
        .checked_add(run_usize)
        .ok_or(HeaderError::Overflow)?;
    if new_len > n_positions {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok((val, run, new_len))
}

/// Stack-buffered mirror of one emitted RLE entry in `encode_profile_runs`
/// (`src/kcount/format.rs:2616-2635`).
pub fn encode_profile_run_entry(
    prev: u32,
    val: u32,
    run: u64,
) -> Result<([u8; 20], usize), HeaderError> {
    if run == 0 || run > MAX_PROFILE_RUN {
        return Err(HeaderError::OutOfRange);
    }
    let delta = (val as i64) - (prev as i64);
    let (d_buf, d_len) = put_uleb_buf(zigzag_encode(delta));
    let (r_buf, r_len) = put_uleb_buf(run - 1);
    let mut out = [0u8; 20];
    let mut i = 0usize;
    while i < d_len {
        out[i] = d_buf[i];
        i += 1;
    }
    let mut j = 0usize;
    while j < r_len {
        out[d_len + j] = r_buf[j];
        j += 1;
    }
    Ok((out, d_len + r_len))
}

// ---------------------------------------------------------------------------
// 4. GRMSPS1 (.spss) header, layout, key checks & PackedBaseStream (`spss.rs`)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParsedSpssPhase1 {
    pub k: usize,
    pub modality: InputModality,
    pub name_len: usize,
    pub n_kmers: u64,
    pub n_simplitigs: u64,
    pub total_bases: u64,
    pub packed_len_u64: u64,
    pub len_field_off: u64,
    pub body_start: u64,
    pub body_remaining: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParsedSpssLayout {
    pub phase1: ParsedSpssPhase1,
    pub lengths_off: u64,
    pub lengths_byte_len: usize,
    pub packed_off: u64,
    pub packed_len: usize,
}

/// Phase 1 mirror of `parse_spss_header_and_layout`
/// (`src/kcount/spss.rs:909-1003`), executed strictly before any dynamic
/// allocation (including `name_bytes`).
pub fn parse_spss_header_phase1(
    head: &[u8],
    file_len: u64,
) -> Result<ParsedSpssPhase1, HeaderError> {
    let min_file_len = (SPSS_HEADER_LEN as u64) + 8;
    if file_len < min_file_len || head.len() < SPSS_HEADER_LEN {
        return Err(HeaderError::Truncated);
    }
    if &head[..8] != MAGIC_SPSS1 {
        return Err(HeaderError::BadMagic);
    }
    let k = head[8] as usize;
    if !(MIN_K..=MAX_K).contains(&k) {
        return Err(HeaderError::UnsupportedK);
    }
    let modality = InputModality::from_byte(head[9])?;
    if head[10..12] != [0u8; 2] {
        return Err(HeaderError::NonZeroReserved);
    }
    let name_len_u32 = read_u32_le(&head[12..16])?;
    let n_kmers = read_u64_le(&head[16..24])?;
    let n_simplitigs = read_u64_le(&head[24..32])?;
    let total_bases = read_u64_le(&head[32..40])?;
    let _fnv64_digest = read_u64_le(&head[40..48])?;

    if n_kmers == 0 {
        if n_simplitigs != 0 || total_bases != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
    } else if n_simplitigs < 1 || n_simplitigs > n_kmers {
        return Err(HeaderError::InconsistentMetadata);
    }

    let overhead_bases = (k as u64 - 1)
        .checked_mul(n_simplitigs)
        .ok_or(HeaderError::Overflow)?;
    let expected_bases = n_kmers
        .checked_add(overhead_bases)
        .ok_or(HeaderError::Overflow)?;
    if total_bases != expected_bases {
        return Err(HeaderError::InconsistentMetadata);
    }

    let packed_len_u64 = total_bases.div_ceil(4);
    let len_field_off = (SPSS_HEADER_LEN as u64)
        .checked_add(name_len_u32 as u64)
        .ok_or(HeaderError::Overflow)?;
    let body_start = len_field_off.checked_add(8).ok_or(HeaderError::Overflow)?;
    if body_start > file_len {
        return Err(HeaderError::Truncated);
    }

    let body_remaining = file_len - body_start;
    let min_body = n_simplitigs
        .checked_add(packed_len_u64)
        .ok_or(HeaderError::Overflow)?;
    if min_body > body_remaining {
        return Err(HeaderError::Truncated);
    }

    let name_len = usize::try_from(name_len_u32).map_err(|_| HeaderError::Overflow)?;

    Ok(ParsedSpssPhase1 {
        k,
        modality,
        name_len,
        n_kmers,
        n_simplitigs,
        total_bases,
        packed_len_u64,
        len_field_off,
        body_start,
        body_remaining,
    })
}

/// Phase 2 mirror of `parse_spss_header_and_layout`
/// (`src/kcount/spss.rs:1014-1070`), validating the 8-byte `lengths_byte_len`
/// field and exact file size before allocating `len_bytes` or `lengths`.
pub fn parse_spss_layout_phase2(
    p1: &ParsedSpssPhase1,
    file_len: u64,
    l_len_buf: &[u8],
) -> Result<ParsedSpssLayout, HeaderError> {
    if l_len_buf.len() < 8 {
        return Err(HeaderError::Truncated);
    }
    let lengths_byte_len_u64 = read_u64_le(&l_len_buf[..8])?;
    if p1.n_simplitigs == 0 {
        if lengths_byte_len_u64 != 0 || p1.packed_len_u64 != 0 {
            return Err(HeaderError::InconsistentMetadata);
        }
    } else if lengths_byte_len_u64 < p1.n_simplitigs {
        return Err(HeaderError::Truncated);
    }

    let packed_off = p1
        .body_start
        .checked_add(lengths_byte_len_u64)
        .ok_or(HeaderError::Overflow)?;
    let expected_total = packed_off
        .checked_add(p1.packed_len_u64)
        .ok_or(HeaderError::Overflow)?;
    if file_len != expected_total {
        return Err(HeaderError::InconsistentMetadata);
    }

    let _ = usize::try_from(p1.n_kmers).map_err(|_| HeaderError::Overflow)?;
    let _ = usize::try_from(p1.n_simplitigs).map_err(|_| HeaderError::Overflow)?;
    let lengths_byte_len =
        usize::try_from(lengths_byte_len_u64).map_err(|_| HeaderError::Overflow)?;
    let packed_len = usize::try_from(p1.packed_len_u64).map_err(|_| HeaderError::Overflow)?;

    Ok(ParsedSpssLayout {
        phase1: *p1,
        lengths_off: p1.body_start,
        lengths_byte_len,
        packed_off,
        packed_len,
    })
}

/// Pure bounds and equality mirror of `verify_spss_digest_slot_and_len`
/// (`src/kcount/spss.rs:134-157`), verifying `[SPSS_DIGEST_START..SPSS_DIGEST_END]`
/// (`[48..80]`) against `expected_len`, `cur_len`, and the open-time 32-byte digest.
pub fn validate_spss_digest_slot_and_len(
    expected_len: u64,
    cur_len: u64,
    expected_digest: &[u8; 32],
    disk_slot: &[u8; 32],
) -> Result<(u64, u64), HeaderError> {
    if cur_len != expected_len {
        return Err(HeaderError::InconsistentMetadata);
    }
    if cur_len < SPSS_DIGEST_END as u64 {
        return Err(HeaderError::Truncated);
    }
    if disk_slot != expected_digest {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok((SPSS_DIGEST_START as u64, SPSS_DIGEST_END as u64))
}

/// Exact key-width check mirroring `write_spss_from_mixed_inner`
/// (`src/kcount/spss.rs:547-553`): requires `k in 5..=64` and exact
/// `width_bytes == want_width` (`8` for `k <= 32`, `16` for `k > 32`).
#[inline]
pub fn validate_spss_write_key_width(k: usize, width_bytes: usize) -> Result<usize, HeaderError> {
    if !(MIN_K..=MAX_K).contains(&k) {
        return Err(HeaderError::UnsupportedK);
    }
    let want_width = if k <= MAX_K_U64 { 8 } else { 16 };
    if width_bytes != want_width {
        return Err(HeaderError::KeyWidthMismatch);
    }
    Ok(want_width)
}

/// Per-key domain, ascending-order, bucket-membership, and canonicity checks
/// mirroring `write_spss_from_mixed_inner` (`src/kcount/spss.rs:547-583`) and
/// `validate_v1_bucket_keys` (`src/kcount/spss.rs:604-641`):
/// - `k in 5..=64` and exact `width_bytes == want_width` (`8` for `k <= 32`, `16` for `k > 32`)
/// - strictly ascending `mixed > p` when `prev_mixed == Some(p)`
/// - `mixed < 4^k` (`mixed <= mask`)
/// - exact bucket membership `bucket_of(mixed, k, BUCKET_BITS) == b` (with `b < BUCKETS`)
///   when `expected_bucket == Some(b)`
/// - `raw < 4^k` (`raw <= mask`)
/// - canonical check `raw <= rc(raw, k)` (accepting even-`k` palindromes `raw == rc`)
#[inline]
pub fn validate_spss_write_key(
    k: usize,
    width_bytes: usize,
    mixed: u128,
    raw: u128,
    expected_bucket: Option<usize>,
    prev_mixed: Option<u128>,
) -> Result<(), HeaderError> {
    validate_spss_write_key_width(k, width_bytes)?;
    if let Some(p) = prev_mixed {
        if mixed <= p {
            return Err(HeaderError::InconsistentMetadata);
        }
    }
    let mask = if 2 * k == 128 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    };
    if mixed > mask {
        return Err(HeaderError::OutOfRange);
    }
    if let Some(b) = expected_bucket {
        if b >= BUCKETS {
            return Err(HeaderError::OutOfRange);
        }
        let got = if k <= MAX_K_U64 {
            bucket_of_u64(mixed as u64, k, BUCKET_BITS)
        } else {
            bucket_of_u128(mixed, k, BUCKET_BITS)
        };
        if got != b {
            return Err(HeaderError::InconsistentMetadata);
        }
    }
    if raw > mask {
        return Err(HeaderError::OutOfRange);
    }
    let rc = if k <= MAX_K_U64 {
        reverse_complement_u64(raw as u64, k) as u128
    } else {
        reverse_complement_u128(raw, k)
    };
    if raw > rc {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok(())
}

/// Trailing padding valid-bit mask and final packed-byte offset mirror of
/// `PackedBaseStream::finish` (`src/kcount/spss.rs:1182-1193`).
#[inline]
pub fn spss_trailing_padding_mask(
    total_bases: u64,
    packed_off: u64,
    packed_len: usize,
) -> Option<(u64, usize, u8)> {
    let rem_bases = (total_bases % 4) as u32;
    if rem_bases != 0 && packed_len > 0 {
        let last_idx = packed_len - 1;
        let last_off = packed_off + (last_idx as u64);
        let valid_mask = (1u8 << (rem_bases * 2)) - 1;
        Some((last_off, last_idx, valid_mask))
    } else {
        None
    }
}

/// Mirrors the single-simplitig ULEB128 length validation step from
/// `open_spss_stream_from_file` (`src/kcount/spss.rs:1241-1257`).
pub fn validate_spss_simplitig_len_step(
    k: usize,
    extra: u64,
    sum_bases: u64,
    total_bases: u64,
) -> Result<(usize, u64), HeaderError> {
    let extra_usize = usize::try_from(extra).map_err(|_| HeaderError::Overflow)?;
    let l = extra_usize.checked_add(k).ok_or(HeaderError::Overflow)?;
    let new_sum = sum_bases
        .checked_add(l as u64)
        .ok_or(HeaderError::Overflow)?;
    if new_sum > total_bases {
        return Err(HeaderError::InconsistentMetadata);
    }
    Ok((l, new_sum))
}

/// Pure sequential 64 KiB chunk refill, hashed-byte tracking, and trailing-byte
/// retention mirror of single-pass `PackedBaseStream`
/// (`src/kcount/spss.rs:1093-1196`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PackedBaseStreamState {
    pub packed_off: u64,
    pub packed_len: usize,
    pub buf_start: usize,
    pub buf_end: usize,
    pub hashed_bytes: usize,
    pub last_byte: Option<u8>,
}

/// Result of one `PackedBaseStream::base_at(base_idx)` call.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PackedBaseAccess {
    /// On a sequential refill, `(file_offset, read_len)` passed to `read_exact_at`
    /// and fed directly into the single-pass `SHA-256` context.
    pub refill: Option<(u64, usize)>,
    /// Index into the 64 KiB buffer (`byte_idx - buf_start`).
    pub buf_index: usize,
    /// Bit shift inside the byte (`(base_idx & 3) * 2`).
    pub bit_shift: usize,
    /// Extracted 2-bit base code (`0..=3`).
    pub base_code: u128,
    /// Remaining unhashed bytes in the packed base section (`packed_len - hashed_bytes`).
    pub remaining_after: usize,
}

impl PackedBaseStreamState {
    pub fn new(packed_off: u64, packed_len: usize) -> Self {
        Self {
            packed_off,
            packed_len,
            buf_start: 0,
            buf_end: 0,
            hashed_bytes: 0,
            last_byte: None,
        }
    }

    /// Mirrors `PackedBaseStream::base_at` (`src/kcount/spss.rs:1135-1172`),
    /// enforcing sequential refill (`byte_idx == hashed_bytes`), no rewind past
    /// `buf_start`, remaining-length bounds, and retention of the final hashed
    /// byte when `buf_end == packed_len`.
    #[inline]
    pub fn step_base_at(
        &mut self,
        base_idx: usize,
        byte_val: u8,
        refill_last_byte: u8,
    ) -> Result<PackedBaseAccess, HeaderError> {
        let byte_idx = base_idx >> 2;
        if byte_idx >= self.packed_len {
            return Err(HeaderError::OutOfRange);
        }
        let refill = if byte_idx >= self.buf_end {
            if byte_idx != self.hashed_bytes {
                return Err(HeaderError::InconsistentMetadata);
            }
            let remaining = self.packed_len - byte_idx;
            let take = remaining.min(SPSS_STREAM_BUF_LEN);
            let file_off = self
                .packed_off
                .checked_add(byte_idx as u64)
                .ok_or(HeaderError::Overflow)?;
            self.buf_start = byte_idx;
            self.buf_end = byte_idx + take;
            self.hashed_bytes = self
                .hashed_bytes
                .checked_add(take)
                .ok_or(HeaderError::Overflow)?;
            if self.buf_end == self.packed_len && take > 0 {
                self.last_byte = Some(refill_last_byte);
            }
            Some((file_off, take))
        } else {
            None
        };
        if byte_idx < self.buf_start {
            return Err(HeaderError::InconsistentMetadata);
        }
        let remaining_after = self
            .packed_len
            .checked_sub(self.hashed_bytes)
            .ok_or(HeaderError::InconsistentMetadata)?;
        let buf_index = byte_idx - self.buf_start;
        let bit_shift = (base_idx & 3) * 2;
        let selected_byte = if refill.is_some()
            && self.buf_end == self.packed_len
            && byte_idx + 1 == self.packed_len
        {
            refill_last_byte
        } else {
            byte_val
        };
        let base_code = ((selected_byte >> bit_shift) & 3) as u128;
        Ok(PackedBaseAccess {
            refill,
            buf_index,
            bit_shift,
            base_code,
            remaining_after,
        })
    }

    /// Mirrors `PackedBaseStream::finish` (`src/kcount/spss.rs:1174-1195`),
    /// enforcing that all `packed_len` bytes were hashed and that trailing
    /// padding bits on the exact final hashed byte are zero.
    #[inline]
    pub fn finish(&self, total_bases: u64) -> Result<(), HeaderError> {
        if self.hashed_bytes != self.packed_len {
            return Err(HeaderError::InconsistentMetadata);
        }
        let rem_bases = (total_bases % 4) as u32;
        if rem_bases != 0 && self.packed_len > 0 {
            let Some(last_byte) = self.last_byte else {
                return Err(HeaderError::InconsistentMetadata);
            };
            let valid_mask = (1u8 << (rem_bases * 2)) - 1;
            if (last_byte & !valid_mask) != 0 {
                return Err(HeaderError::NonZeroReserved);
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 5. Count finalization & ZigZag / ULEB128
// ---------------------------------------------------------------------------

/// Mirrors `finalize_u32_count` (`src/kcount/superkmer.rs:1618-1628`) for `u32`
/// count capping at `MAX_COUNT = 2^32 - 1`.
#[inline]
pub fn finalize_u32_count(raw: u64, allow_saturation: bool) -> Result<(u32, bool), HeaderError> {
    if raw <= MAX_COUNT as u64 {
        Ok((raw as u32, false))
    } else if allow_saturation {
        Ok((MAX_COUNT, true))
    } else {
        Err(HeaderError::SaturationRefused)
    }
}

/// Mirrors `zigzag_encode` (`src/kcount/format.rs:2604-2606`).
#[inline]
pub fn zigzag_encode(delta: i64) -> u64 {
    ((delta << 1) ^ (delta >> 63)) as u64
}

/// Mirrors `zigzag_decode` (`src/kcount/format.rs:2609-2611`).
#[inline]
pub fn zigzag_decode(z: u64) -> i64 {
    ((z >> 1) as i64) ^ -((z & 1) as i64)
}

/// Stack-buffered mirror of `put_uleb` (`src/kcount/format.rs:2574-2580`).
#[inline]
pub fn put_uleb_buf(mut v: u64) -> ([u8; 10], usize) {
    let mut out = [0u8; 10];
    let mut len = 0usize;
    while v >= 0x80 {
        out[len] = (v as u8) | 0x80;
        len += 1;
        v >>= 7;
    }
    out[len] = v as u8;
    len += 1;
    (out, len)
}

/// Mirrors `get_uleb` (`src/kcount/format.rs:2582-2601`).
#[inline]
pub fn get_uleb(data: &[u8], pos: &mut usize) -> Result<u64, HeaderError> {
    let mut v = 0u64;
    let mut shift = 0u32;
    loop {
        let Some(&b) = data.get(*pos) else {
            return Err(HeaderError::Truncated);
        };
        *pos += 1;
        let low = (b & 0x7f) as u64;
        if shift == 63 && b > 1 {
            return Err(HeaderError::Overflow);
        }
        v |= low << shift;
        if b < 0x80 {
            return Ok(v);
        }
        shift += 7;
        if shift >= 64 {
            return Err(HeaderError::Overflow);
        }
    }
}
