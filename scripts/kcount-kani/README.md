# Standalone Offline Kani Verification Harness (`grm kcount`)

Self-contained, zero-dependency Rust crate (`scripts/kcount-kani`) that formally verifies the pure bit-level, checked-header, RLE-expansion, and streaming-index kernels of `grm kcount` using Kani CBMC plus exact algebraic unit proofs.

This crate is intentionally isolated from the repository workspace:

- Zero edits to root `Cargo.toml`, root `Cargo.lock`, `.github/workflows/ci.yml`, `src/`, `tests/`, or `docs/`.
- Zero `#[cfg(kani)]` attributes anywhere in root `src/`.
- Offline verification targets exact upstream kernels from `feat/kcount-1-keys-formats` (`81d1978d`) and `feat/kcount-3-archive-preflight` (`1553841e`).

## Audited Source Provenance

| Upstream Ref | Commit | Verified Kernels |
|---|---|---|
| `feat/kcount-1-keys-formats` | `81d1978d` | `src/dna.rs` (`KmerSpace`, `undo_xorshift`, `inverse_mod_2_64`), `src/kcount/key.rs` (`reverse_complement_u64`/`u128`, `KmerSpace64`/`128`, `bucket_of`/`bucket_floor`, rolling 2-bit step, `undo_xorshift_u128`, `inverse_mod_2_128`), `src/kcount/format.rs` (`.grk` 72-byte header and bucket math, `.ktab` 80-byte header and `saturated_counts <= counts_at_cap`, `.prof.bin` 72-byte header with modality/flags/`saturated_counts <= counts_at_cap` and `MAX_PROFILE_RUN = 256` / `86x` RLE bound, `zigzag`, `uleb128`), `src/kset.rs` (`BUCKET_BITS`, `BUCKETS`) |
| `feat/kcount-3-archive-preflight` | `1553841e` | `src/kcount/spss.rs` (`.spss` 80-byte header and layout phases 1 and 2, trailing-padding bitmask and file offset, `PackedBaseStream` 64 KiB chunk refill/index bounds, simplitig ULEB128 length accumulation step) |
| Pure arithmetic spec | N/A | `finalize_u32_count(raw, allow_saturation)` exact clamping specification at `MAX_COUNT = u32::MAX` |

Modeling note: `anyhow::Result<T>` is mapped to a zero-allocation `Copy` enum `Result<T, HeaderError>` in `src/header_kernel.rs` so CBMC does not symbolically model `std::fmt` heap allocation, while preserving every branch condition, slice index, `checked_*`, `div_ceil`, and `try_from` check line-for-line against upstream code.

## Reproduction Commands (Zero Edits to Root `Cargo.toml`)

Run on Linux x86_64 (including WSL2 Ubuntu 24.04) with at least 1 GiB free under `/tmp`:

```bash
# 1. Run exact algebraic & golden-vector unit tests + strict clippy:
cd scripts/kcount-kani
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-test cargo test -- --nocapture
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-test cargo clippy --all-targets -- -D warnings

# 2. Install Kani 0.68.0 into an isolated directory under /tmp:
export KANI_HOME=/tmp/grm-kani-audit/kani-home
export PATH="/tmp/grm-kani-audit/kani-bin/bin:$HOME/.cargo/bin:$PATH"
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-install \
  cargo install --locked --root /tmp/grm-kani-audit/kani-bin kani-verifier --version 0.68.0
cargo kani setup

# 3. Verify all 19 symbolic proof harnesses:
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-kani cargo kani --output-format terse

# 4. Clean up temporary build and Kani toolchain artifacts:
rm -rf /tmp/grm-kani-audit
```

## Verification Toolchain & Summary

| Component | Version / Measurement |
|---|---|
| Verifier | `Kani Rust Verifier 0.68.0 (cargo plugin)` |
| Model Checker Backend | `CBMC 6.11.0 (cbmc-6.11.0)` |
| Kani Nightly Rustc | `rustc 1.100.0-nightly (8925ea358 2026-08-20)` (`nightly-2026-08-21-x86_64-unknown-linux-gnu`) |
| Host Rustc / Cargo | `rustc 1.98.1 (48a229cea 2026-09-01)` / `cargo 1.98.1 (797e8a9bc 2026-08-05)` |
| Environment | Linux x86_64 (WSL2 Ubuntu 24.04) |
| Kani Harnesses | `19 / 19 VERIFIED` (`2,609 / 2,609` CBMC checks passed, `0` failed, `2` unreachable) |
| Total Time | `472.99 s` wall time (`444.25 s` CBMC solver time across 19 harnesses) |
| Unit Tests & Clippy | `4 / 4` passed (`0.00 s`); `cargo clippy --all-targets -- -D warnings` clean |
| Peak Temp Disk Usage | `545 MiB` (`517 MiB` Kani + target, `28 MiB` test/clippy target) |

## Kani CBMC Symbolic Proof Summary

| # | Proof Harness | Kernel / Property Verified | Domain / Unwind | CBMC Checks | Status | Solver Time |
|---|---|---|---|---:|---|---:|
| 1 | `proof_rc_u64_swar_equals_slow_and_laws_all_k` | `key.rs` / `dna.rs`: SWAR `reverse_complement_u64` == slow loop, `rc <= mask`, involution, canonical symmetry | All `k in 5..=32`, all `u64` (`2^64`), `unwind(34)` | 136 (1 unreachable) | VERIFIED | 10.84 s |
| 2 | `proof_rc_u128_swar_equals_slow_and_laws_all_k` | `key.rs`: SWAR `reverse_complement_u128` == slow loop, `rc <= mask`, involution, canonical symmetry (incl. `k = 64`) | All `k in 5..=64`, all `u128` (`2^128`), `unwind(66)` | 136 (1 unreachable) | VERIFIED | 22.40 s |
| 3 | `proof_key64_no_overflow_shifts_buckets_rolling_all_k` | `key.rs` / `dna.rs`: `k64` shift scaling, mask, `bucket_of`/`bucket_floor`, `rolling_step_u64`, `packed_2bit` indexing | All `k in 5..=32`, all `u64`, `1 <= bucket_bits <= 2k`, `i < len` | 140 | VERIFIED | 2.31 s |
| 4 | `proof_key128_no_overflow_shifts_buckets_rolling_all_k` | `key.rs`: `k128` shift scaling, mask, `bucket_of`/`bucket_floor`, `rolling_step_u128` (incl. `k = 64`) | All `k in 5..=64`, all `u128`, `1 <= bucket_bits <= 2k` | 132 | VERIFIED | 2.16 s |
| 5 | `proof_undo_xorshift_u64_bijective_all_k` | `dna.rs`: `undo_xorshift_u64` exact two-sided inverse, range `<= mask`, no overflow | All `k in 5..=32`, all 3 shifts, all `x <= mask(k)`, `unwind(6)` | 97 | VERIFIED | 2.52 s |
| 6 | `proof_undo_xorshift_u128_bijective_all_k` | `key.rs`: `undo_xorshift_u128` exact two-sided inverse, range `<= mask`, no overflow | All `k in 33..=64`, all 4 shifts, all `x <= mask(k)`, `unwind(6)` | 98 | VERIFIED | 12.43 s |
| 7 | `proof_mixer_pipeline_no_overflow_and_range_all_k` | `key.rs` / `dna.rs`: full 2-round `u64` and 3-round `u128` shift/mask pipelines without overflow or bits above `2k` | All `k in 5..=64`, masked inputs, abstract post-mul `& mask`, `unwind(6)` | 133 | VERIFIED | 7.20 s |
| 8 | `proof_grk_header_no_panic_and_alloc_bounds` | `format.rs`: `.grk` 72-byte header parser (`GRMKGR1\0`), no panic/overflow, `name_len + table_len <= file_len - 72` | Every slice `0..=72`, all `file_len: u64` | 213 | VERIFIED | 4.21 s |
| 9 | `proof_grk_bucket_step_and_read_bounds` | `format.rs`: `.grk` per-bucket offset/count step and `read_bucket` file offset/length bounds | All symbolic `u64`/`u32`/`usize` | 33 | VERIFIED | 5.29 s |
| 10 | `proof_ktab_header_and_sections_no_panic_and_alloc_bounds` | `format.rs`: `.ktab` 80-byte header (`GRMKTB1\0`), section partition, and `saturated_counts <= counts_at_cap` enforcement | Every slice `0..=80`, all `file_len`, `counts_at_cap`, `observed_max` | 306 | VERIFIED | 32.18 s |
| 11 | `proof_ktab_bucket_step_no_overflow` | `format.rs`: `.ktab` per-bucket key/count offset validation and count sum overflow freedom | All symbolic `u64`/`u32`/`bool` | 24 | VERIFIED | 4.19 s |
| 12 | `proof_ktab_decode_guards_no_overflow` | `format.rs`: `decode_bucket_keys` and `decode_bucket_counts` pre-allocation bounds guards | All symbolic `usize`/`u32`/`u8`/`bool` | 85 | VERIFIED | 61.38 s |
| 13 | `proof_profile_header_and_record_no_panic_and_alloc_bounds` | `format.rs`: `.prof.bin` 72-byte header (`GRMPRF1\0`, modality, flags, `saturated_counts <= counts_at_cap`) + per-record `86x` cap and `pos + remaining == file_len` | Every slice `0..=72`, record headers `0..=4` + `0..=24`, all `u64` | 294 | VERIFIED | 132.80 s |
| 14 | `proof_profile_rle_expansion_bound_and_step` | `format.rs`: `MAX_PROFILE_RUN = 256` RLE expansion bound (`decoded_counts <= 86 * payload_bytes`), guard, inductive decoder step, and encoder round-trip | Every slice `0..=12`, all `prev, val: u32`, all `run in 1..=256`, `unwind(12)` | 180 | VERIFIED | 116.79 s |
| 15 | `proof_spss_header_and_layout_no_panic_and_alloc_bounds` | `spss.rs`: `.spss` 80-byte header and layout phases 1 and 2 (`GRMSPS1\0`) + trailing-padding file offset and bitmask bounds | Every slice `0..=80` + `0..=8`, all `file_len: u64` | 299 | VERIFIED | 22.20 s |
| 16 | `proof_spss_packed_base_stream_and_length_bounds` | `spss.rs`: `PackedBaseStream` 64 KiB refill/index/shift bounds and simplitig ULEB128 length accumulation step | All valid layouts, buffer windows, `base_idx < total_bases`, `k in 5..=64` | 147 | VERIFIED | 4.05 s |
| 17 | `proof_finalize_u32_count_exact_spec` | Pure spec: `finalize_u32_count(raw, allow_saturation)` exact iff behavior | All `raw: u64` (`2^64`) x `{false, true}` | 14 | VERIFIED | 0.08 s |
| 18 | `proof_zigzag_bijection_all_i64_u64` | `format.rs`: `zigzag_encode` / `zigzag_decode` exact bijection and zero overflow (incl. `i64::MIN`) | All `i64`, all `u64` (`2^64`) | 6 | VERIFIED | 0.04 s |
| 19 | `proof_uleb128_roundtrip_and_no_panic` | `format.rs`: `put_uleb` / `get_uleb` exact round-trip and panic/shift-overflow freedom | All `v: u64` (`2^64`), every slice `0..=10`, `unwind(12)` | 136 | VERIFIED | 1.18 s |
| **Total** | **19 harnesses** | | | **2,609 checks (0 failed)** | **19 / 19 VERIFIED** | **444.25 s** |

The 2 unreachable checks in harnesses 1 and 2 are the defensive `assert!((MIN_K..=MAX_K).contains(&k))` / `debug_assert!` panic branches that Kani proved unreachable under the harness precondition `k in MIN_K..=MAX_K`.

## Compositional Exact Proof of Mixer Bijectivity (`k = 5..=64`)

64-bit and 128-bit modular multiplication round-trips are intentionally not bit-blasted inside CBMC. Full-domain bijectivity across all `2^(2k)` values for every `k = 5..=64` is established compositionally:

1. **Xorshift steps (Kani CBMC):** `proof_undo_xorshift_u64_bijective_all_k` and `proof_undo_xorshift_u128_bijective_all_k` symbolically verify over all `2^64` / `2^128` masked values that every scaled right-xorshift round is bijective on `[0, 2^(2k) - 1]` with exact two-sided inverse `undo_xorshift`.
2. **Modular multiplications (exact algebraic check in `cargo test`):** `exact_algebraic_mixer_bijectivity_all_k_5_to_64` checks for every `k in 5..=64` that every multiplier `m` is odd, stays within `mask(k)`, and satisfies `(m * m_inv) & mask == 1` and `(m_inv * m) & mask == 1`. By associativity of multiplication in `Z / 2^(2k) Z`, each multiplication step is an exact automorphism with inverse `m_inv` over all `2^(2k)` elements.
3. **Composition and golden parity:** Composing bijections yields a bijection (`unmix(mix(x)) == x` and `mix(unmix(x)) == x`). `golden_vectors_match_upstream_key_rs` pins all 24 golden vectors from `src/kcount/key.rs` at `k = 33, 45, 61, 64`.

## Explicit Scope Boundaries

These Kani proofs verify pure bit-level arithmetic, fixed-size header parsing, pre-allocation bounds, single-entry RLE expansion math, and single-step stream indexing. They do **not** cover:

- Multi-kilobyte file bodies (full Golomb-Rice `BitReader` decoding loops over arbitrary bucket payloads, full multi-simplitig ULEB128 length and base expansion loops, or multi-record `.prof.bin` decoding loops).
- Full-file SHA-256 computation and digest comparison.
- OS filesystem and `FileExt::read_exact_at` I/O error paths.
- Global allocator OOM behavior or fallible `Vec::try_reserve` failure injection.
- Parallel sorting, concurrency, or disk-atomic write/rename sequences.

Damaged-file fuzzing, truncated/mutated-corpus tests, and end-to-end integrity tests must remain in the main test suite alongside these header and kernel proofs.
