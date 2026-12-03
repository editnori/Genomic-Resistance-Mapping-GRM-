# Standalone Kani Verification Harness (`grm kcount`)

Self-contained, zero-dependency Rust crate (`scripts/kcount-kani`) containing Kani CBMC symbolic proof harnesses, live-engine hash drift checks, and exact algebraic unit tests for the pure bit-level, checked-header, RLE-expansion, SPSS key-validation, and streaming-index kernels of `grm kcount`.

This crate is intentionally isolated from the repository Cargo workspace:

- Root `Cargo.toml`, root `Cargo.lock`, `src/`, `tests/`, and `docs/` stay untouched.
- Zero `#[cfg(kani)]` attributes anywhere in root `src/`.
- `.github/workflows/ci.yml` adds one hosted check step at the end of `rust-lint` (`cargo fmt --check`, `cargo clippy --locked --all-targets -- -D warnings`, and `cargo test --locked` against `scripts/kcount-kani/Cargo.toml` with committed `scripts/kcount-kani/Cargo.lock`).
- Pure-Rust kernel mirrors are synchronized with `main` (`b69b11dd`). The SHA-256 drift test `cited_engine_ranges_match_pinned_hashes` fails when a cited live engine source range changes, whereas edits outside those cited ranges or edits in the `scripts/kcount-kani` kernel copies pass it.

## Synchronized Source Provenance

| Upstream Ref | Commit | Mirrored Kernels |
|---|---|---|
| `main` | `b69b11dd` | `src/dna.rs` (`MIN_K`, `MAX_K`, `KmerSpace`, SWAR `reverse_complement`, `undo_xorshift`, `inverse_mod_2_64`), `src/kcount/key.rs` (`reverse_complement_u64`/`u128`, `KmerSpace64`/`128`, `bucket_of`/`bucket_floor`, rolling 2-bit step, `undo_xorshift_u128`, `inverse_mod_2_128`), `src/kset.rs` (`BUCKET_BITS`, `BUCKETS`), `src/kcount/format.rs` (constants, `InputModality::from_byte`, `.grk` 72-byte header and bucket math via `parse_grk_parts`, `.ktab` 80-byte header via `parse_ktab_parts`, `min_count` bounds, and `saturated_counts <= counts_at_cap`, `.prof.bin` 72-byte header via `parse_profile_header_bytes` / `read_profiles_verified` with modality/flags/`saturated_counts <= counts_at_cap` and `MAX_PROFILE_RUN = 256` / `86x` RLE bound, `zigzag`, `uleb128`), `src/kcount/superkmer.rs` (`finalize_u32_count(raw, allow_saturation)` exact clamping at `MAX_COUNT = u32::MAX`), `src/kcount/spss.rs` (`.spss` 80-byte header and layout phases 1 and 2 via `parse_spss_header_and_layout`, `write_spss_from_mixed` and `validate_v1_bucket_keys` exact key-width / strictly ascending order / bucket membership / `< 4^k` / even-`k` palindrome checks, `[48..80]` digest-slot bounds via `verify_spss_digest_slot_and_len`, single-pass `PackedBaseStream` sequential 64 KiB refill and trailing zero-bit padding check, simplitig ULEB128 length accumulation step via `open_spss_stream_with_header_check` / `open_spss_stream_from_file`) |

Modeling note: `scripts/kcount-kani` is an extracted pure-Rust kernel mirror (not an unedited source copy). `anyhow::Result<T>` is mapped to a zero-allocation `Copy` enum `Result<T, HeaderError>` in `src/header_kernel.rs` so CBMC does not symbolically model `std::fmt` heap allocation, while preserving the branch conditions, slice indices, `checked_*`, `div_ceil`, and `try_from` guards of the live code. Three intentional defensive additions exist in the mirror relative to the live engine:

- `validate_ktab_decoded_counts_meta` adds two defensive `.ktab` checks (`counts_at_cap > h.n_kmers` and `observed_min > observed_max` when `h.n_kmers > 0`) that hold automatically when live `KtabReader::read_all` tallies counts from decoded buckets.
- `validate_grk_read_bucket` uses `end.checked_sub(start)` where live `GrKsetReader::read_verified_key_bucket` relies on monotonic offsets already verified by `parse_grk_parts` and computes `usize::try_from(end - start)`.
- `validate_spss_write_key` adds a bucket-bounds check (`expected_bucket >= BUCKETS` returns `Err(HeaderError::OutOfRange)`), where live `write_spss_from_mixed` / `validate_v1_bucket_keys` iterates `0..BUCKETS`.

## Local Reproduction Commands (Zero Edits to Root `Cargo.toml`)

Run on Linux x86_64 (including WSL2 Ubuntu 24.04):

```bash
# 1. Run formatting, strict clippy, and unit / drift / algebraic tests:
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-test cargo fmt --manifest-path scripts/kcount-kani/Cargo.toml --check
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-test cargo clippy --manifest-path scripts/kcount-kani/Cargo.toml --locked --all-targets -- -D warnings
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-test cargo test --manifest-path scripts/kcount-kani/Cargo.toml --locked -- --nocapture

# 2. Install Kani 0.68.0 into an isolated directory under /tmp/grm-kani-audit
#    (about 448 MB in 5 downloads and about 2.5 GB on disk):
mkdir -p /tmp/grm-kani-audit/{cargo-home,rustup-home,kani-home,kani-bin}
cp -a "$(dirname "$(command -v rustup)")" /tmp/grm-kani-audit/cargo-home/bin
export CARGO_HOME=/tmp/grm-kani-audit/cargo-home
export RUSTUP_HOME=/tmp/grm-kani-audit/rustup-home
export KANI_HOME=/tmp/grm-kani-audit/kani-home
export PATH="/tmp/grm-kani-audit/kani-bin/bin:$CARGO_HOME/bin:$PATH"
rustup toolchain install 1.98.1 --profile minimal --no-self-update
rustup default 1.98.1
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-install \
  cargo install --locked --root /tmp/grm-kani-audit/kani-bin kani-verifier --version 0.68.0
cargo kani setup

# 3. Verify all 20 #[kani::proof] harnesses:
cd scripts/kcount-kani
CARGO_TARGET_DIR=/tmp/grm-kani-audit/target-kani cargo kani --output-format terse

# 4. Clean up temporary build and Kani toolchain artifacts:
rm -rf /tmp/grm-kani-audit
```

## Verification Status

- **Verified code commit:** `f01b5fbabe9f69c497672ccbc6e82163ec43c533` (zero kernel, proof-harness, `Cargo.lock`, or workflow logic changes after `f01b5fbabe9f69c497672ccbc6e82163ec43c533`; the follow-up commit updated only this `README.md`, and the `origin/main` `b69b11dd` merge updated only the `main` provenance SHA, doc comments, and the shifted `src/kcount/spss.rs` line citation `1241-1257` -> `1238-1254` with unchanged SHA-256).
- **Host Rust toolchain:** `rustc 1.98.1 (48a229cea 2026-09-01)` (`cargo 1.98.1 (797e8a9bc 2026-08-05)`): `cargo fmt --check`, `cargo clippy --locked --all-targets -- -D warnings`, and `cargo test --locked` pass (`10 / 10` tests passing, `0` failed, `0` ignored, pinning `49` live engine source ranges and `108` golden mixer vectors across `k = 5..=32` and `k = 33, 45, 61, 64`).
- **Kani CBMC verification:** `20 / 20` `#[kani::proof]` harnesses verified (`Complete - 20 successfully verified harnesses, 0 failures, 20 total`) via `cargo kani --output-format terse` using Kani `0.68.0` (`Kani Rust Verifier 0.68.0 (cargo plugin)`), Kani bundled nightly toolchain `nightly-2026-08-21-x86_64-unknown-linux-gnu` (`rustc 1.100.0-nightly (8925ea358 2026-08-20)`), and CBMC `6.11.0 (cbmc-6.11.0)`.

## Kani CBMC Proof Harness Inventory (20 `#[kani::proof]` Harnesses)

| # | Proof Harness | Kernel / Property Modeled | Domain / Unwind |
|---|---|---|---|
| 1 | `proof_rc_u64_swar_equals_slow_and_laws_all_k` | `key.rs` / `dna.rs`: both SWAR `reverse_complement` orderings == slow loop, `rc <= mask`, involution, canonical symmetry | All `k in 5..=32`, all `u64` (`2^64`), `unwind(34)` |
| 2 | `proof_rc_u128_swar_equals_slow_and_laws_all_k` | `key.rs`: SWAR `reverse_complement_u128` == slow loop, `rc <= mask`, involution, canonical symmetry (incl. `k = 64`) | All `k in 5..=64`, all `u128` (`2^128`), `unwind(66)` |
| 3 | `proof_key64_no_overflow_shifts_buckets_rolling_all_k` | `key.rs` / `dna.rs`: `k64` shift scaling, mask, `bucket_of`/`bucket_floor`, `rolling_step_u64` exact rolling reverse-complement parity, `packed_2bit` indexing | All `k in 5..=32`, all `u64`, `1 <= bucket_bits <= 2k`, `i < len` |
| 4 | `proof_key128_no_overflow_shifts_buckets_rolling_all_k` | `key.rs`: `k128` shift scaling, mask, `bucket_of`/`bucket_floor`, `rolling_step_u128` exact rolling reverse-complement parity (incl. `k = 64`) | All `k in 5..=64`, all `u128`, `1 <= bucket_bits <= 2k` |
| 5 | `proof_undo_xorshift_u64_bijective_all_k` | `dna.rs`: `undo_xorshift` exact two-sided inverse, range `<= mask`, no overflow | All `k in 5..=32`, all 3 shifts, all `x <= mask(k)`, `unwind(6)` |
| 6 | `proof_undo_xorshift_u128_bijective_all_k` | `key.rs`: `undo_xorshift_u128` exact two-sided inverse, range `<= mask`, no overflow | All `k in 33..=64`, all 4 shifts, all `x <= mask(k)`, `unwind(6)` |
| 7 | `proof_mixer_pipeline_no_overflow_and_range_all_k` | `key.rs` / `dna.rs`: full 2-round `u64` and 3-round `u128` shift/mask pipelines without overflow or bits above `2k` | All `k in 5..=64`, masked inputs, abstract post-mul `& mask`, `unwind(6)` |
| 8 | `proof_grk_header_no_panic_and_alloc_bounds` | `format.rs` (`parse_grk_parts`): `.grk` 72-byte header parser (`GRMKGR1\0`), valid acceptance, magic/k/bucket_bits/key_width/modality/reserved checks, truncation rejection, `name_len + table_len <= file_len - 72` | Every slice `0..=72`, all `file_len: u64` |
| 9 | `proof_grk_bucket_step_and_read_bounds` | `format.rs`: `.grk` per-bucket offset/count step (including shortest valid bucket `plen == 1 + c.div_ceil(8)` acceptance) and `read_bucket` bucket (`bucket < BUCKETS`) and file offset/length bounds | All symbolic `u64`/`u32`/`usize` |
| 10 | `proof_ktab_header_and_sections_no_panic_and_alloc_bounds` | `format.rs` (`parse_ktab_parts`, `KtabReader::read_all`): `.ktab` 80-byte header (`GRMKTB1\0`), valid acceptance, field/flags/modality/reserved checks, section partition (`key_off_0 == 0`, `count_off_0 == 0`, presence-only zero count bytes), `min_count` bounds, `saturated_counts <= counts_at_cap` | Every slice `0..=80`, all `file_len`, `observed_min`, `observed_max`, `counts_at_cap` |
| 11 | `proof_ktab_bucket_step_no_overflow` | `format.rs`: `.ktab` per-bucket key/count offset validation (including shortest valid bucket `klen == 1 + c.div_ceil(8)` and `clen == 0`/`1` acceptance) and count sum overflow freedom | All symbolic `u64`/`u32`/`bool` |
| 12 | `proof_ktab_decode_guards_no_overflow` | `format.rs`: `decode_bucket_keys` (Rice limit `r <= 2k - BUCKET_BITS`, shortest valid bucket) and `decode_bucket_counts` (all-one `bytes_len == 1`, tiered, u16-escape, presence-only) pre-allocation bounds guards | All symbolic `usize`/`u32`/`u8`/`bool` |
| 13 | `proof_profile_header_and_record_no_panic_and_alloc_bounds` | `format.rs` (`parse_profile_header_bytes`, `read_profiles_verified`): `.prof.bin` 72-byte header (`GRMPRF1\0`, modality, flags, reserved byte 11, `saturated_counts <= counts_at_cap`) + per-record `n_pos == seq_len` acceptance, `86x` cap, and `pos + remaining` invariant | Every slice `0..=72`, record headers `0..=4` + `0..=24`, all `u64` |
| 14 | `proof_profile_rle_expansion_bound_and_step` | `format.rs`: `MAX_PROFILE_RUN = 256` RLE expansion bound (`decoded_counts <= 86 * payload_bytes`), guard, inductive decoder step, and encoder round-trip | Every slice `0..=12`, all `prev, val: u32`, all `run in 1..=256`, `unwind(12)` |
| 15 | `proof_spss_header_and_layout_no_panic_and_alloc_bounds` | `spss.rs` (`parse_spss_header_and_layout`, `verify_spss_digest_slot_and_len`): `.spss` 80-byte header and layout phases 1 and 2 (`GRMSPS1\0`), valid acceptance (empty with zero `lengths_byte_len`/`packed_len`, and `n_simplitigs == n_kmers`), modality/reserved/base-count checks, `[48..80]` digest-slot bounds, trailing-padding bitmask | Every slice `0..=80` + `0..=8`, all `file_len: u64`, `[u8; 32]` digests |
| 16 | `proof_spss_packed_base_stream_and_length_bounds` | `spss.rs` (`PackedBaseStream`, `open_spss_stream_from_file`): single-pass sequential 64 KiB refill, remaining-length arithmetic, trailing zero-bit padding check on final hashed byte, `[48..80]` digest-slot non-overlap, and simplitig ULEB128 length step (including exact last-simplitig acceptance) | All valid sequential buffer windows, arbitrary `base_idx`, `k in 5..=64` |
| 17 | `proof_spss_write_key_width_range_and_palindrome` | `spss.rs` (`write_spss_from_mixed`, `validate_v1_bucket_keys`): exact key-width invariant (`width_bytes == want_width`), strictly ascending order (`mixed > prev`), bucket membership (`bucket_of(mixed) == b`), `< 4^k` bound, and even-`k` palindrome acceptance (`x <= rc`) | All `k`, `width_bytes`, `mixed: u128`, `raw: u128`, `expected_bucket`, `prev_mixed` |
| 18 | `proof_finalize_u32_count_exact_spec` | `superkmer.rs`: `finalize_u32_count(raw, allow_saturation)` exact iff behavior | All `raw: u64` (`2^64`) x `{false, true}` |
| 19 | `proof_zigzag_bijection_all_i64_u64` | `format.rs`: `zigzag_encode` / `zigzag_decode` exact bijection and zero overflow (incl. `i64::MIN`) | All `i64`, all `u64` (`2^64`) |
| 20 | `proof_uleb128_roundtrip_and_no_panic` | `format.rs`: `put_uleb` / `get_uleb` exact round-trip, continuation-bit and 10th-byte `<= 1` checks (`u64::MAX` accepted, `0x02` rejected), and panic/shift-overflow freedom | All `v: u64` (`2^64`), every slice `0..=10`, `unwind(12)` |

## Compositional Exact Proof of Mixer Bijectivity (`k = 5..=64`)

64-bit and 128-bit modular multiplication round-trips are intentionally not bit-blasted inside CBMC. Full-domain bijectivity across all `2^(2k)` values for every `k = 5..=64` is established compositionally:

1. **Xorshift steps (Kani CBMC):** `proof_undo_xorshift_u64_bijective_all_k` and `proof_undo_xorshift_u128_bijective_all_k` symbolically verify over all `2^64` / `2^128` masked values that every scaled right-xorshift round is bijective on `[0, 2^(2k) - 1]` with exact two-sided inverse `undo_xorshift`.
2. **Modular multiplications (exact algebraic check in `cargo test`):** `exact_algebraic_mixer_bijectivity_all_k_5_to_64` checks for every `k in 5..=64` that every multiplier `m` is odd, stays within `mask(k)`, and satisfies `(m * m_inv) & mask == 1` and `(m_inv * m) & mask == 1`. By associativity of multiplication in `Z / 2^(2k) Z`, each multiplication step is an exact automorphism with inverse `m_inv` over all `2^(2k)` elements.
3. **Composition and golden parity:** Composing bijections yields a bijection (`unmix(mix(x)) == x` and `mix(unmix(x)) == x`). `golden_vectors_match_upstream_key_rs` pins 84 golden vectors across every `k = 5..=32` from live `src/dna.rs` alongside all 24 golden vectors from `src/kcount/key.rs` at `k = 33, 45, 61, 64`.

## Explicit Scope Boundaries

These Kani proofs verify pure bit-level arithmetic, fixed-size header parsing, pre-allocation bounds, single-entry RLE expansion math, per-key SPSS invariants, and single-step sequential stream indexing. They do **not** cover:

- Multi-kilobyte file bodies (full Golomb-Rice `BitReader` decoding loops over arbitrary bucket payloads, full multi-simplitig ULEB128 length and base expansion loops, or multi-record `.prof.bin` decoding loops).
- Full-file SHA-256 computation and digest comparison.
- OS filesystem and `FileExt::read_exact_at` I/O error paths.
- Global allocator OOM behavior or fallible `Vec::try_reserve` failure injection.
- Parallel sorting, concurrency, or disk-atomic write/rename sequences.

Damaged-file fuzzing, truncated/mutated-corpus tests, and end-to-end integrity tests must remain in the main test suite alongside these header and kernel proofs.
