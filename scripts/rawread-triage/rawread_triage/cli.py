"""Offline command-line interface for GRM v17 raw-read triage and hygiene guards."""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import sys
from typing import Any, Sequence

from .classify import (
    PlasmidEvidence,
    RrnaTargetRange,
    RrnaVariantCall,
    audit_study_concentration,
    classify_plasmid_hits,
    detect_coding_indels,
    detect_tmp_smx_ratio_mix,
    filter_rrna_calls,
)
from .sanitize import (
    ZeroIdViolationError,
    assert_zero_id_payload,
    render_zero_id_markdown,
    sanitize_payload,
    sanitize_text,
)
from .stats import AssociationFeature, evaluate_association_scan


class _DuplicateJsonKeyError(ValueError):
    """Raised when a JSON object contains duplicate keys before dict construction."""


def _reject_duplicate_json_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise _DuplicateJsonKeyError(
                "duplicate JSON object key detected; deduplicate keys before exporting"
            )
        out[key] = val
    return out


def _loads_json_strict_keys(text: str) -> Any:
    return json.loads(text, object_pairs_hook=_reject_duplicate_json_pairs)


def _load_json(path: pathlib.Path) -> Any:
    return _loads_json_strict_keys(path.read_text(encoding="utf-8-sig").lstrip("\ufeff"))


def _write_json(path: pathlib.Path | None, payload: Any, *, sanitize: bool = True) -> None:
    out_obj = sanitize_payload(payload) if sanitize else payload
    if sanitize:
        assert_zero_id_payload(out_obj)
    text = json.dumps(out_obj, indent=2, sort_keys=True) + "\n"
    if path is None:
        sys.stdout.write(text)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")


def _cmd_classify_plasmids(args: argparse.Namespace) -> int:
    raw = _load_json(pathlib.Path(args.input))
    items = raw if isinstance(raw, list) else raw.get("hits", [])
    evidences = [
        PlasmidEvidence(
            locus=str(item["locus"]),
            coverage_breadth=float(item["coverage_breadth"]),
            relative_depth=float(item["relative_depth"]),
            assembly_present=bool(item.get("assembly_present", False)),
            mapped_reads=int(item.get("mapped_reads", 0)),
            integron_scar_loci=tuple(item.get("integron_scar_loci", ())),
        )
        for item in items
    ]
    decisions = classify_plasmid_hits(evidences)
    _write_json(
        pathlib.Path(args.out) if args.out else None,
        {"decisions": [d.to_dict() for d in decisions]},
        sanitize=True,
    )
    return 0


def _cmd_filter_rrna(args: argparse.Namespace) -> int:
    raw = _load_json(pathlib.Path(args.input))
    calls_raw = raw if isinstance(raw, list) else raw.get("calls", [])
    targets_raw = None if isinstance(raw, list) else raw.get("targets")
    calls = [
        RrnaVariantCall(
            rrna_locus=str(c["rrna_locus"]),
            position=int(c["position"]),
            ref_base=str(c["ref_base"]),
            alt_base=str(c["alt_base"]),
            allele_fraction=float(c["allele_fraction"]),
            total_depth=int(c["total_depth"]),
            alt_reads=int(c["alt_reads"]),
        )
        for c in calls_raw
    ]
    targets = (
        [
            RrnaTargetRange(
                rrna_locus=str(t["rrna_locus"]),
                start_pos=int(t["start_pos"]),
                end_pos=int(t["end_pos"]),
            )
            for t in targets_raw
        ]
        if targets_raw is not None
        else None
    )
    decision = filter_rrna_calls(args.drug, calls, targets=targets)
    _write_json(
        pathlib.Path(args.out) if args.out else None,
        decision.to_dict(),
        sanitize=True,
    )
    return 0


def _cmd_detect_indels(args: argparse.Namespace) -> int:
    raw = _load_json(pathlib.Path(args.input))
    window_raw = raw.get("codon_window")
    window = (int(window_raw[0]), int(window_raw[1])) if window_raw else None
    variants = [(int(v[0]), str(v[1]), str(v[2])) for v in raw.get("variants", [])]
    hits = detect_coding_indels(
        gene=str(raw["gene"]),
        cds_start=int(raw["cds_start"]),
        cds_end=int(raw["cds_end"]),
        strand=str(raw.get("strand", "+")),
        variants=variants,
        codon_window=window,
        min_abs_bp=int(raw.get("min_abs_bp", 3)),
        max_abs_bp=int(raw.get("max_abs_bp", 30)),
        in_frame_only=bool(raw.get("in_frame_only", True)),
        insertions_only=bool(raw.get("insertions_only", False)),
    )
    _write_json(
        pathlib.Path(args.out) if args.out else None,
        {"indels": [h.to_dict() for h in hits]},
        sanitize=True,
    )
    return 0


def _cmd_audit_cohort(args: argparse.Namespace) -> int:
    raw = _load_json(pathlib.Path(args.input))
    report: dict[str, Any] = {
        "schema": "grm-rawread-triage-v1",
        "cohort": str(raw.get("cohort", "unnamed")),
    }
    drug = str(raw.get("drug", ""))

    if "mic_records" in raw:
        report["tmp_smx_ratio_mix"] = detect_tmp_smx_ratio_mix(
            drug, raw["mic_records"]
        ).to_dict()

    if "study_records" in raw:
        report["study_concentration"] = audit_study_concentration(
            raw["study_records"]
        ).to_dict()

    if "plasmid_hits" in raw:
        evs = [
            PlasmidEvidence(
                locus=str(item["locus"]),
                coverage_breadth=float(item["coverage_breadth"]),
                relative_depth=float(item["relative_depth"]),
                assembly_present=bool(item.get("assembly_present", False)),
                mapped_reads=int(item.get("mapped_reads", 0)),
                integron_scar_loci=tuple(item.get("integron_scar_loci", ())),
            )
            for item in raw["plasmid_hits"]
        ]
        report["plasmid_triage"] = [d.to_dict() for d in classify_plasmid_hits(evs)]

    if "rrna_calls" in raw:
        calls = [
            RrnaVariantCall(
                rrna_locus=str(c["rrna_locus"]),
                position=int(c["position"]),
                ref_base=str(c["ref_base"]),
                alt_base=str(c["alt_base"]),
                allele_fraction=float(c["allele_fraction"]),
                total_depth=int(c["total_depth"]),
                alt_reads=int(c["alt_reads"]),
            )
            for c in raw["rrna_calls"]
        ]
        report["rrna_gate"] = filter_rrna_calls(drug, calls).to_dict()

    if "association_features" in raw:
        feats = [
            AssociationFeature(
                feature_id=str(f["feature_id"]),
                cases_pos=int(f["cases_pos"]),
                ctrls_pos=int(f["ctrls_pos"]),
            )
            for f in raw["association_features"]
        ]
        scan = evaluate_association_scan(
            feats,
            n_cases=int(raw["n_cases"]),
            n_controls=int(raw["n_controls"]),
            fdr_threshold=float(raw.get("fdr_threshold", 0.05)),
        )
        report["association_scan"] = scan.to_dict()

    sanitized = sanitize_payload(report)
    assert_zero_id_payload(sanitized)

    out_json = pathlib.Path(args.out_json) if args.out_json else None
    _write_json(out_json, sanitized, sanitize=True)

    if args.out_md:
        md_path = pathlib.Path(args.out_md)
        md_path.parent.mkdir(parents=True, exist_ok=True)
        md_path.write_text(render_zero_id_markdown(sanitized), encoding="utf-8")
    return 0


def _cmd_sanitize(args: argparse.Namespace) -> int:
    in_path = pathlib.Path(args.input)
    text = in_path.read_text(encoding="utf-8-sig").lstrip("\ufeff")
    parsed_json: Any = None
    is_json_value = False
    try:
        parsed_json = _loads_json_strict_keys(text)
        is_json_value = isinstance(parsed_json, (dict, list, str))
    except _DuplicateJsonKeyError as exc:
        sys.stderr.write(f"ERROR: {exc}\n")
        return 2
    except json.JSONDecodeError:
        is_json_value = False

    if args.strict:
        try:
            assert_zero_id_payload(text)
            if is_json_value:
                assert_zero_id_payload(parsed_json)
        except ZeroIdViolationError as exc:
            sys.stderr.write(f"ERROR: {exc}\n")
            return 2
        cleaned = text
    else:
        try:
            if isinstance(parsed_json, (dict, list)):
                cleaned_obj = sanitize_payload(parsed_json)
                assert_zero_id_payload(cleaned_obj)
                cleaned = json.dumps(cleaned_obj, indent=2, sort_keys=True) + "\n"
                assert_zero_id_payload(cleaned)
            elif is_json_value and isinstance(parsed_json, str):
                cleaned_str = sanitize_text(parsed_json)
                assert_zero_id_payload(cleaned_str)
                cleaned = json.dumps(cleaned_str) + "\n"
                assert_zero_id_payload(cleaned)
            else:
                cleaned = sanitize_text(text)
                assert_zero_id_payload(cleaned)
        except (ZeroIdViolationError, ValueError) as exc:
            sys.stderr.write(f"ERROR: {exc}\n")
            return 2

    if args.out:
        out_path = pathlib.Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(cleaned, encoding="utf-8")
    else:
        sys.stdout.write(cleaned)
    return 0


def _paths_alias(path_a: pathlib.Path, path_b: pathlib.Path) -> bool:
    """Return True if two paths refer to the same file (via path resolution or hard link)."""
    if os.path.normcase(str(path_a.resolve())) == os.path.normcase(str(path_b.resolve())):
        return True
    try:
        if path_a.exists() and path_b.exists() and os.path.samefile(path_a, path_b):
            return True
    except OSError:
        return False
    return False


def _cmd_render_card(args: argparse.Namespace) -> int:
    # Lazily import triage_card so existing stdlib-only subcommands stay NumPy-free.
    selective_dir = pathlib.Path(__file__).resolve().parents[2] / "selective"
    if str(selective_dir) not in sys.path:
        sys.path.insert(0, str(selective_dir))
    try:
        import triage_card  # noqa: E402
    except ImportError as exc:
        sys.stderr.write(f"ERROR: render-card requires numpy and scripts/selective/triage_card.py ({exc})\n")
        return 2

    in_path = pathlib.Path(args.input)
    out_json_path: pathlib.Path | None = pathlib.Path(args.out_json) if args.out_json else None
    out_html_path: pathlib.Path | None = pathlib.Path(args.out_html) if args.out_html else None

    try:
        if out_json_path is not None and _paths_alias(in_path, out_json_path):
            raise ValueError("--out-json must not point to the same file as --input")
        if out_html_path is not None and _paths_alias(in_path, out_html_path):
            raise ValueError("--out-html must not point to the same file as --input")
        if out_json_path is not None and out_html_path is not None and _paths_alias(out_json_path, out_html_path):
            raise ValueError("--out-json and --out-html must resolve to distinct file paths")

        bundle = triage_card.load_triage_bundle(in_path)
        _, json_text, html_text = triage_card.run_triage_card_pipeline(
            bundle,
            reject_input_ids=bool(args.reject_input_ids),
            title=args.title,
        )
        if out_json_path is not None:
            out_json_path.parent.mkdir(parents=True, exist_ok=True)
            out_json_path.write_text(json_text, encoding="utf-8")
        elif out_html_path is None:
            sys.stdout.write(json_text)

        if out_html_path is not None:
            out_html_path.parent.mkdir(parents=True, exist_ok=True)
            out_html_path.write_text(html_text, encoding="utf-8")
    except (ZeroIdViolationError, ValueError, json.JSONDecodeError, OSError, RecursionError, OverflowError) as exc:
        err_msg = sanitize_text(str(exc), field_name="sample_id")
        sys.stderr.write(f"ERROR: {err_msg}\n")
        return 2

    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="rawread-triage",
        description="GRM v17 offline raw-read triage and zero-ID hygiene CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_pl = sub.add_parser("classify-plasmids", help="Classify two-tier raw-read plasmid hits.")
    p_pl.add_argument("--input", required=True, help="Input JSON file.")
    p_pl.add_argument("--out", help="Optional output JSON path (default stdout).")
    p_pl.set_defaults(func=_cmd_classify_plasmids)

    p_rr = sub.add_parser("filter-rrna", help="Apply drug-gated ribosomal rRNA target filtering.")
    p_rr.add_argument("--drug", required=True, help="Antibiotic name.")
    p_rr.add_argument("--input", required=True, help="Input JSON file.")
    p_rr.add_argument("--out", help="Optional output JSON path (default stdout).")
    p_rr.set_defaults(func=_cmd_filter_rrna)

    p_in = sub.add_parser("detect-indels", help="Detect in-frame or frameshift coding indels.")
    p_in.add_argument("--input", required=True, help="Input JSON file.")
    p_in.add_argument("--out", help="Optional output JSON path (default stdout).")
    p_in.set_defaults(func=_cmd_detect_indels)

    p_au = sub.add_parser("audit-cohort", help="Run full offline cohort hygiene & triage audit.")
    p_au.add_argument("--input", required=True, help="Input cohort bundle JSON.")
    p_au.add_argument("--out-json", help="Optional zero-ID JSON output path.")
    p_au.add_argument("--out-md", help="Optional zero-ID Markdown summary path.")
    p_au.set_defaults(func=_cmd_audit_cohort)

    p_sa = sub.add_parser("sanitize", help="Strip or strictly reject forbidden sample/run IDs.")
    p_sa.add_argument("--input", required=True, help="Input text/JSON/Markdown file.")
    p_sa.add_argument("--out", help="Optional sanitized output file (default stdout).")
    p_sa.add_argument(
        "--strict",
        action="store_true",
        help="Fail with exit code 2 if any forbidden identifier is present.",
    )
    p_sa.set_defaults(func=_cmd_sanitize)

    p_rc = sub.add_parser(
        "render-card",
        aliases=["triage-card"],
        help="Run tabular triage engine and emit strict-sanitized JSON + HTML diagnostic card.",
    )
    p_rc.add_argument("--input", required=True, help="Input structured JSON triage bundle.")
    p_rc.add_argument("--out-json", help="Optional strict-sanitized JSON report output path.")
    p_rc.add_argument("--out-html", help="Optional self-contained HTML diagnostic card output path.")
    p_rc.add_argument("--title", help="Optional display title override for HTML diagnostic card.")
    p_rc.add_argument(
        "--reject-input-ids",
        action="store_true",
        help="Fail with exit code 2 if any forbidden accession or portal ID appears in raw input.",
    )
    p_rc.set_defaults(func=_cmd_render_card)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
