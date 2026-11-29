#!/usr/bin/env python3
"""Reproducible generator for tests/kmer_bench/golden_grm.json.

Invokes a real `grm` binary (`grm count`, `grm matrix`, and
`grm exp-input-build unitigs`) on deterministic synthetic FASTA fixtures so
every non-input value in `tests/kmer_bench/golden_grm.json` is written by `grm`
itself. Does not import `parity.py` or `synthetic.py`.
"""

import argparse
import gzip
import hashlib
import json
import pathlib
import struct
import subprocess
import sys
import tempfile
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

GOLDEN_FORMAT = "grm-kmer-bench-golden-v1"


def _reject_nonfinite_json_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant not allowed: {token}")


def _loads_strict_json(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_nonfinite_json_constant)
_MASK64 = 0xFFFF_FFFF_FFFF_FFFF
_BASES = "ACGT"
_KSET_MAGIC = b"GRMKSET1"
_BUCKET_BITS = 10
_BUCKETS = 1 << _BUCKET_BITS

# Exact canonical k-mer input vectors for each k (all verified canonical: x <= rc(x)).
MIX_INPUT_VECTORS: Mapping[int, Tuple[Tuple[str, int], ...]] = {
    5: (
        ("vec_5_0", 0),
        ("vec_5_1", 1),
        ("vec_5_2", 245),
        ("vec_5_3", 218),
        ("vec_5_4", 416),
    ),
    15: (
        ("vec_15_0", 0),
        ("vec_15_1", 1),
        ("vec_15_2", 101481398),
        ("vec_15_3", 410826300),
        ("vec_15_4", 180950600),
    ),
    21: (
        ("vec_21_0", 0),
        ("vec_21_1", 1),
        ("vec_21_2", 155782146538),
        ("vec_21_3", 656132031204),
        ("vec_21_4", 686851697666),
    ),
    31: (
        ("vec_31_0", 0),
        ("vec_31_1", 1),
        ("vec_31_2", 1965157849939024705),
        ("vec_31_3", 1199383543131688078),
        ("vec_31_4", 192830206429477432),
    ),
    32: (
        ("vec_32_0", 0),
        ("vec_32_1", 1),
        ("vec_32_2", 7554685907978836252),
        ("vec_32_3", 2057005880542917574),
        ("vec_32_4", 13640885551432399520),
    ),
}


class _SplitMix64:
    """Self-contained SplitMix64 matching synthetic.DeterministicRng."""

    __slots__ = ("state",)

    def __init__(self, seed: int) -> None:
        self.state = seed & _MASK64

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E37_79B9_7F4A_7C15) & _MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58_476D_1CE4_E5B9) & _MASK64
        z = ((z ^ (z >> 27)) * 0x94D0_49BB_1331_11EB) & _MASK64
        return (z ^ (z >> 31)) & _MASK64

    def random_dna(self, length: int) -> str:
        out: List[str] = []
        rem = length
        while rem > 0:
            word = self.next_u64()
            take = min(rem, 32)
            for _ in range(take):
                out.append(_BASES[word & 3])
                word >>= 2
            rem -= take
        return "".join(out)


def _decode_kmer(x: int, k: int) -> str:
    return "".join(_BASES[(x >> (2 * i)) & 3] for i in range(k - 1, -1, -1))


def _sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _run_grm(grm_bin: pathlib.Path, args: Sequence[str], cwd: pathlib.Path) -> None:
    proc = subprocess.run(
        [str(grm_bin), *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"grm failed (exit {proc.returncode}) on {' '.join(args)}:\n"
            f"stdout: {proc.stdout}\nstderr: {proc.stderr}"
        )


def _stage_species(
    grm_data: pathlib.Path,
    species: str,
    fastas: Mapping[str, bytes],
) -> None:
    fasta_dir = grm_data / "fasta"
    sp_dir = grm_data / "species" / species
    fasta_dir.mkdir(parents=True, exist_ok=True)
    sp_dir.mkdir(parents=True, exist_ok=True)
    (sp_dir / "genomes.txt").write_text("\n".join(fastas.keys()) + "\n", encoding="utf-8")
    for gid, raw in fastas.items():
        dst = fasta_dir / f"{gid}.fna.gz"
        with dst.open("wb") as fh:
            with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=6, mtime=0) as gz:
                gz.write(raw)


def _extract_single_mixed_value(kset_raw: bytes) -> int:
    """Extracts the single u64 value stored in a 1-k-mer .kset written by grm."""
    if len(kset_raw) < 24 or kset_raw[:8] != _KSET_MAGIC:
        raise ValueError("invalid grm kset header")
    k, bucket_bits, _res, n_kmers, name_len = struct.unpack_from("<BBHQI", kset_raw, 8)
    if bucket_bits != _BUCKET_BITS or n_kmers != 1:
        raise ValueError(f"expected single-kmer kset (bucket_bits={bucket_bits}, n_kmers={n_kmers})")
    off_start = 24 + name_len
    offsets = struct.unpack_from(f"<{_BUCKETS + 1}Q", kset_raw, off_start)
    counts = struct.unpack_from(f"<{_BUCKETS}I", kset_raw, off_start + (_BUCKETS + 1) * 8)
    data_start = off_start + (_BUCKETS + 1) * 8 + _BUCKETS * 4
    found: List[int] = []
    bits = 2 * k
    for b in range(_BUCKETS):
        if counts[b] == 0:
            continue
        chunk = kset_raw[data_start + offsets[b] : data_start + offsets[b + 1]]
        gap = 0
        shift = 0
        for byte in chunk:
            gap |= (byte & 0x7F) << shift
            if byte < 0x80:
                break
            shift += 7
        found.append((b << (bits - _BUCKET_BITS)) + gap)
    if len(found) != 1:
        raise ValueError(f"expected 1 decoded value, got {len(found)}")
    return found[0]


def _build_kset_fixture_fasta(k: int) -> bytes:
    rng = _SplitMix64(2000 + k)
    s1a = rng.random_dna(180)
    s1b = rng.random_dna(90).lower()
    s1c = rng.random_dna(70)
    s2 = rng.random_dna(160)
    return f">c1\n{s1a}NNNNN{s1b}\n@{s1c}\n>c2\n{s2}\n".encode("ascii")


def _build_6genome_fastas() -> Dict[str, bytes]:
    rng = _SplitMix64(3001)
    b6 = rng.random_dna(140)
    b5 = rng.random_dna(130)
    b4 = rng.random_dna(120)
    b3 = rng.random_dna(110)
    b2 = rng.random_dna(100)
    uniques = [rng.random_dna(90) for _ in range(6)]
    genomes: Dict[str, bytes] = {}
    for g in range(6):
        contigs = [f">core\n{b6}"]
        if g < 5:
            contigs.append(f">s5\n{b5}")
        if g < 4:
            contigs.append(f">s4\n{b4}")
        if g < 3:
            contigs.append(f">s3\n{b3}")
        if g < 2:
            contigs.append(f">s2\n{b2}")
        contigs.append(f">u{g}\n{uniques[g]}")
        genomes[f"syn_g{g:04d}"] = ("\n".join(contigs) + "\n").encode("ascii")
    return genomes


def _build_10genome_fastas() -> Dict[str, bytes]:
    rng = _SplitMix64(3002)
    core = rng.random_dna(100)
    blocks = [rng.random_dna(80) for _ in range(5)]
    uniques = [rng.random_dna(60) for _ in range(10)]
    genomes: Dict[str, bytes] = {}
    for g in range(10):
        contigs = [f">core\n{core}"]
        if g in (0, 1, 8, 9):
            contigs.append(f">b0\n{blocks[0]}")
        if g in (1, 2, 7, 8, 9):
            contigs.append(f">b1\n{blocks[1]}")
        if g in (0, 9):
            contigs.append(f">b2\n{blocks[2]}")
        if g in (2, 3, 4, 5, 6, 7, 8):
            contigs.append(f">b3\n{blocks[3]}")
        if g != 9:
            contigs.append(f">b4\n{blocks[4]}")
        contigs.append(f">u{g}\n{uniques[g]}")
        genomes[f"syn_g{g:04d}"] = ("\n".join(contigs) + "\n").encode("ascii")
    return genomes


def _parse_genomes_tsv(path: pathlib.Path) -> List[List[Any]]:
    rows: List[List[Any]] = []
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for ln in lines[1:]:
        parts = ln.split("\t")
        rows.append([parts[0], int(parts[1]), int(parts[2]), int(parts[3])])
    return rows


def generate_golden(grm_bin: pathlib.Path) -> Dict[str, Any]:
    """Runs `grm_bin` on all deterministic fixtures and collects grm-written outputs."""
    grm_bin = pathlib.Path(grm_bin).resolve()
    if not grm_bin.is_file():
        raise FileNotFoundError(f"grm binary not found: {grm_bin}")

    with tempfile.TemporaryDirectory(prefix="grm_golden_") as tmp:
        root = pathlib.Path(tmp)

        # 1. Single-k-mer mix vectors via real `grm count`.
        mix_vectors: Dict[str, List[Dict[str, Any]]] = {}
        for k in (5, 15, 21, 31, 32):
            entries: List[Dict[str, Any]] = []
            d = root / f"mix_k{k}"
            fastas = {
                name: f">{name}\n{_decode_kmer(x, k)}\n".encode("ascii")
                for name, x in MIX_INPUT_VECTORS[k]
            }
            _stage_species(d, "vec", fastas)
            _run_grm(
                grm_bin,
                ["--data", str(d), "count", "--species", "vec", "--k", str(k), "--allow-missing-catalog"],
                cwd=root,
            )
            kdir = d / "species" / "vec" / "ksets"
            for name, x in MIX_INPUT_VECTORS[k]:
                kset_raw = (kdir / f"{name}.kset").read_bytes()
                sidecar = _loads_strict_json((kdir / f"{name}.json").read_text(encoding="utf-8"))
                entries.append({
                    "fnv1a64_digest": sidecar["kset_digest"],
                    "header_24_hex": kset_raw[:24].hex(),
                    "kset_bytes": len(kset_raw),
                    "kset_sha256": _sha256_bytes(kset_raw),
                    "mixed": _extract_single_mixed_value(kset_raw),
                    "name": name,
                    "x": x,
                })
            mix_vectors[str(k)] = entries

        # 2. Multi-contig .kset fixtures via real `grm count`.
        kset_fixtures: Dict[str, Dict[str, Any]] = {}
        for k in (5, 15, 21, 31, 32):
            name = f"syn_k{k}"
            d = root / f"kset_k{k}"
            _stage_species(d, "kfx", {name: _build_kset_fixture_fasta(k)})
            _run_grm(
                grm_bin,
                ["--data", str(d), "count", "--species", "kfx", "--k", str(k), "--allow-missing-catalog"],
                cwd=root,
            )
            kdir = d / "species" / "kfx" / "ksets"
            kset_raw = (kdir / f"{name}.kset").read_bytes()
            sidecar = _loads_strict_json((kdir / f"{name}.json").read_text(encoding="utf-8"))
            kset_fixtures[str(k)] = {
                "fnv1a64_digest": sidecar["kset_digest"],
                "header_24_hex": kset_raw[:24].hex(),
                "kset_bytes": len(kset_raw),
                "kset_sha256": _sha256_bytes(kset_raw),
                "n_kmers": int(sidecar["n_kmers"]),
                "name": name,
                "seed": 2000 + k,
            }

        # 3. Matrix fixtures via real `grm count` + `grm matrix`.
        matrix_fixtures: Dict[str, Dict[str, Any]] = {}
        cohort6_data: Optional[pathlib.Path] = None
        for label, seed, k, fastas in (
            ("cohort6_k31", 3001, 31, _build_6genome_fastas()),
            ("cohort10_k21", 3002, 21, _build_10genome_fastas()),
        ):
            d = root / f"mat_{label}"
            if label == "cohort6_k31":
                cohort6_data = d
            _stage_species(d, label, fastas)
            _run_grm(
                grm_bin,
                ["--data", str(d), "count", "--species", label, "--k", str(k), "--allow-missing-catalog"],
                cwd=root,
            )
            _run_grm(
                grm_bin,
                ["--data", str(d), "matrix", "--species", label, "--min-support", "2"],
                cwd=root,
            )
            mdir = d / "species" / label / "matrix"
            mjson_raw = (mdir / "matrix.json").read_bytes()
            mjson = _loads_strict_json(mjson_raw.decode("utf-8"))
            matrix_fixtures[label] = {
                "k": int(mjson["k"]),
                "kmer_offsets_bin_sha256": _sha256_file(mdir / "kmer_offsets.bin"),
                "kmers_bin_sha256": _sha256_file(mdir / "kmers.bin"),
                "kmers_core": int(mjson["kmers_core"]),
                "kmers_distinct": int(mjson["kmers_distinct"]),
                "kmers_kept": int(mjson["kmers_kept"]),
                "kmers_rare": int(mjson["kmers_rare"]),
                "kset_digests": list(mjson["kset_digests"]),
                "matrix_json_sha256": _sha256_bytes(mjson_raw),
                "min_support": int(mjson["min_support"]),
                "n_genomes": len(mjson["genomes"]),
                "n_patterns": int(mjson["n_patterns"]),
                "patterns_bin_sha256": _sha256_file(mdir / "patterns.bin"),
                "seed": seed,
                "support_bin_sha256": _sha256_file(mdir / "support.bin"),
            }

        # 4. Unitig build fixture on cohort6_k31 via real `grm exp-input-build unitigs`.
        assert cohort6_data is not None
        u6_out = root / "u6_out"
        _run_grm(
            grm_bin,
            [
                "--data", str(cohort6_data), "exp-input-build", "unitigs",
                "--species", "cohort6_k31", "--graph", "grm", "--out", str(u6_out),
            ],
            cwd=root,
        )
        u6_build = _loads_strict_json((u6_out / "build.json").read_text(encoding="utf-8"))
        u6_mat = u6_out / "matrix"
        unitig_fixture: Dict[str, Any] = {
            "genomes_tsv_rows": _parse_genomes_tsv(u6_out / "genomes.tsv"),
            "graph_kmers": int(u6_build["graph_kmers"]),
            "k": 31,
            "kmers_without_unitig": int(u6_build["kmers_without_unitig"]),
            "matrix_kmer_offsets_bin_sha256": _sha256_file(u6_mat / "kmer_offsets.bin"),
            "matrix_kmers_bin_sha256": _sha256_file(u6_mat / "kmers.bin"),
            "matrix_patterns": int(u6_build["matrix_patterns"]),
            "matrix_patterns_bin_sha256": _sha256_file(u6_mat / "patterns.bin"),
            "matrix_support_bin_sha256": _sha256_file(u6_mat / "support.bin"),
            "matrix_values_core": int(u6_build["matrix_values_core"]),
            "matrix_values_kept": int(u6_build["matrix_values_kept"]),
            "matrix_values_rare": int(u6_build["matrix_values_rare"]),
            "pairs_held": int(u6_build["pairs_held"]),
            "pairs_in_part": int(u6_build["pairs_in_part"]),
            "seed": 3001,
            "unitigs": int(u6_build["unitigs"]),
        }

        # 5. 1-SNP k=31 unitig equality fixture via real `grm exp-input-build unitigs --outside`.
        snp_seed = 4001
        snp_len = 220
        snp_pos = 110
        snp_k = 31
        rng = _SplitMix64(snp_seed)
        back = rng.random_dna(snp_len)
        var_chars = list(back)
        var_chars[snp_pos] = "C" if var_chars[snp_pos] == "A" else "A"
        var_s = "".join(var_chars)
        snp_fastas = {
            "syn_ref_0": f">c0\n{back}\n".encode("ascii"),
            "syn_ref_1": f">c0\n{back}\n".encode("ascii"),
            "syn_var_0": f">c0\n{var_s}\n".encode("ascii"),
            "syn_var_1": f">c0\n{var_s}\n".encode("ascii"),
        }
        snp_data = root / "snp_data"
        _stage_species(snp_data, "snp_eq", snp_fastas)
        _run_grm(
            grm_bin,
            ["--data", str(snp_data), "count", "--species", "snp_eq", "--k", str(snp_k), "--allow-missing-catalog"],
            cwd=root,
        )
        _run_grm(
            grm_bin,
            ["--data", str(snp_data), "matrix", "--species", "snp_eq", "--min-support", "2"],
            cwd=root,
        )
        # Analytical 4 unitigs of a single-SNP bubble at snp_pos in a 220-bp non-repetitive sequence.
        outside_fa = root / "snp_outside.fa"
        outside_fa.write_text(
            f">left\n{back[:snp_pos]}\n"
            f">ref_allele\n{back[snp_pos - snp_k + 1 : snp_pos + snp_k]}\n"
            f">alt_allele\n{var_s[snp_pos - snp_k + 1 : snp_pos + snp_k]}\n"
            f">right\n{back[snp_pos + 1 :]}\n",
            encoding="ascii",
        )
        snp_out = root / "snp_out"
        _run_grm(
            grm_bin,
            [
                "--data", str(snp_data), "exp-input-build", "unitigs",
                "--species", "snp_eq", "--graph", "grm",
                "--outside-unitigs", str(outside_fa), "--out", str(snp_out),
            ],
            cwd=root,
        )
        snp_build = _loads_strict_json((snp_out / "build.json").read_text(encoding="utf-8"))
        snp_mat = snp_out / "matrix"
        unitig_snp_equality: Dict[str, Any] = {
            "equality": snp_build["equality"],
            "genomes_tsv_rows": _parse_genomes_tsv(snp_out / "genomes.tsv"),
            "graph_kmers": int(snp_build["graph_kmers"]),
            "k": snp_k,
            "kmers_without_unitig": int(snp_build["kmers_without_unitig"]),
            "length": snp_len,
            "matrix_kmer_offsets_bin_sha256": _sha256_file(snp_mat / "kmer_offsets.bin"),
            "matrix_kmers_bin_sha256": _sha256_file(snp_mat / "kmers.bin"),
            "matrix_patterns": int(snp_build["matrix_patterns"]),
            "matrix_patterns_bin_sha256": _sha256_file(snp_mat / "patterns.bin"),
            "matrix_support_bin_sha256": _sha256_file(snp_mat / "support.bin"),
            "matrix_values_core": int(snp_build["matrix_values_core"]),
            "matrix_values_kept": int(snp_build["matrix_values_kept"]),
            "matrix_values_rare": int(snp_build["matrix_values_rare"]),
            "pairs_held": int(snp_build["pairs_held"]),
            "pairs_in_part": int(snp_build["pairs_in_part"]),
            "seed": snp_seed,
            "snp_pos": snp_pos,
            "unitigs": int(snp_build["unitigs"]),
        }

        return {
            "format": GOLDEN_FORMAT,
            "kset_fixtures": kset_fixtures,
            "matrix_fixtures": matrix_fixtures,
            "mix_vectors": mix_vectors,
            "unitig_fixture": unitig_fixture,
            "unitig_snp_equality": unitig_snp_equality,
        }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Generate or verify tests/kmer_bench/golden_grm.json using a real grm binary."
    )
    p.add_argument("--grm-bin", required=True, help="Path to a compiled grm binary.")
    p.add_argument(
        "--out",
        default=str(pathlib.Path(__file__).resolve().parents[2] / "tests" / "kmer_bench" / "golden_grm.json"),
        help="Output golden_grm.json path.",
    )
    p.add_argument(
        "--check",
        action="store_true",
        help="Verify that --out matches fresh grm output byte for byte without modifying it.",
    )
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    payload = generate_golden(pathlib.Path(args.grm_bin))
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    out_path = pathlib.Path(args.out)
    if args.check:
        if not out_path.is_file():
            print(f"missing golden file: {out_path}", file=sys.stderr)
            return 1
        existing = out_path.read_text(encoding="utf-8")
        if existing != rendered:
            print(f"golden file differs from real grm output: {out_path}", file=sys.stderr)
            return 1
        print(f"verified {out_path} matches real grm output byte for byte", flush=True)
        return 0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(rendered, encoding="utf-8")
    print(f"wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
