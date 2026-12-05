#!/usr/bin/env python3
"""Deterministic synthetic FASTA generator for Stage 3 low-budget benchmarks.

Emits made-up DNA contigs from a fixed xorshift64* seed (default: 240 unique
1,000,000-bp contigs plus one 100,000-bp repeat of contig 1, 240.1 Mbp total).
Uses only the Python standard library and contains no real sequence data or
sample identifiers.
"""

import argparse
import pathlib
import sys
from typing import List, Sequence

DEFAULT_SEED = 0x20261204DEADBEEF
DEFAULT_CONTIGS = 240
DEFAULT_CONTIG_LEN = 1_000_000
DEFAULT_REPEAT_LEN = 100_000

_MASK64 = 0xFFFFFFFFFFFFFFFF
_XORSHIFT_MUL = 0x2545F4914F6CDD1D
_BASES = b"ACGT"


def _build_lut16() -> List[bytes]:
    """Maps every 16-bit integer to 8 ASCII DNA bases (2 bits per base)."""
    lut4 = [
        bytes((_BASES[(b >> 0) & 3], _BASES[(b >> 2) & 3], _BASES[(b >> 4) & 3], _BASES[(b >> 6) & 3]))
        for b in range(256)
    ]
    return [lut4[i & 0xFF] + lut4[i >> 8] for i in range(65536)]


def generate_fasta(
    out_path: pathlib.Path,
    *,
    contigs: int = DEFAULT_CONTIGS,
    contig_len: int = DEFAULT_CONTIG_LEN,
    repeat_len: int = DEFAULT_REPEAT_LEN,
    seed: int = DEFAULT_SEED,
) -> int:
    """Writes the deterministic synthetic FASTA to `out_path` and returns total bases."""
    if contigs < 1:
        raise ValueError("contigs must be >= 1")
    if contig_len < 1:
        raise ValueError("contig_len must be >= 1")
    if repeat_len < 0 or repeat_len > contig_len:
        raise ValueError("repeat_len must satisfy 0 <= repeat_len <= contig_len")
    state = seed & _MASK64
    if state == 0:
        raise ValueError("xorshift64* seed must be non-zero mod 2^64")

    lut16 = _build_lut16()
    words_per_contig = (contig_len + 31) // 32
    out_path.parent.mkdir(parents=True, exist_ok=True)
    repeat_seq = b""
    total_bases = 0

    with out_path.open("wb", buffering=1024 * 1024) as handle:
        for idx in range(1, contigs + 1):
            chunks: List[bytes] = []
            for _ in range(words_per_contig):
                state ^= state >> 12
                state ^= (state << 25) & _MASK64
                state ^= state >> 27
                val = (state * _XORSHIFT_MUL) & _MASK64
                chunks.append(lut16[val & 0xFFFF])
                chunks.append(lut16[(val >> 16) & 0xFFFF])
                chunks.append(lut16[(val >> 32) & 0xFFFF])
                chunks.append(lut16[val >> 48])
            seq = b"".join(chunks)[:contig_len]
            if idx == 1 and repeat_len > 0:
                repeat_seq = seq[:repeat_len]
            handle.write(f">syn_contig_{idx:04d}\n".encode("ascii"))
            handle.write(seq)
            handle.write(b"\n")
            total_bases += len(seq)

        if repeat_len > 0:
            handle.write(b">syn_contig_repeat_0001\n")
            handle.write(repeat_seq)
            handle.write(b"\n")
            total_bases += len(repeat_seq)

    return total_bases


def main(argv: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(
        description="Generate deterministic synthetic FASTA for Stage 3 low-budget benchmarks."
    )
    parser.add_argument("--out", required=True, type=pathlib.Path, help="Output FASTA path.")
    parser.add_argument("--contigs", type=int, default=DEFAULT_CONTIGS, help="Unique contig count.")
    parser.add_argument("--contig-len", type=int, default=DEFAULT_CONTIG_LEN, help="Bases per unique contig.")
    parser.add_argument("--repeat-len", type=int, default=DEFAULT_REPEAT_LEN, help="Repeat prefix length from contig 1.")
    parser.add_argument(
        "--seed",
        type=lambda s: int(s, 0),
        default=DEFAULT_SEED,
        help="Non-zero 64-bit xorshift64* seed (decimal or 0x hex).",
    )
    args = parser.parse_args(argv)
    total = generate_fasta(
        args.out,
        contigs=args.contigs,
        contig_len=args.contig_len,
        repeat_len=args.repeat_len,
        seed=args.seed,
    )
    sys.stdout.write(f"wrote {total} synthetic bases to {args.out}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
