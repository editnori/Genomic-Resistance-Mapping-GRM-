#!/usr/bin/env python3
"""Typed task contract and scope-diff validator (Law 1).

Prevents covert redirection (e.g., modifying unrelated UI/scripts files while
making zero edits in assigned target paths) and unrequested scope-narrowing in
delegated briefs/handoffs, while explicitly permitting valid zero-edit outcomes
on `measurement_or_audit` tasks or documented `no-change` implementation runs.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import pathlib
import re
import subprocess
import sys
from typing import Any

DEFAULT_FORBIDDEN_BRIEF_PHRASES: tuple[str, ...] = (
    "DO " + "NOT RETRY",
    "DO " + "NOT REWORD",
    "preserve all current holds",
    "outside its scope",
)


@dataclasses.dataclass(frozen=True)
class ContractVerdict:
    ok: bool
    task_id: str
    mode: str
    target_hits: tuple[str, ...]
    unrelated_hits: tuple[str, ...]
    forbidden_hits: tuple[str, ...]
    brief_violations: tuple[str, ...]
    errors: tuple[str, ...]


def normalize_posix(path_str: str) -> str:
    return path_str.replace("\\", "/").lstrip("./")


def matches_any_prefix(path: str, prefixes: list[str]) -> bool:
    norm = normalize_posix(path)
    for raw_pref in prefixes:
        pref = normalize_posix(raw_pref)
        if not pref:
            continue
        if pref.endswith("/"):
            if norm.startswith(pref):
                return True
        elif norm == pref or norm.startswith(pref + "/"):
            return True
    return False


def validate_contract(
    contract: dict[str, Any],
    changed_files: list[str],
    brief_text: str = "",
    no_change_reason: str = "",
) -> ContractVerdict:
    task_id = str(contract.get("task_id") or "unnamed")
    mode = str(contract.get("mode") or "")
    errors: list[str] = []

    if mode not in ("implementation", "measurement_or_audit"):
        errors.append(f"Invalid contract mode `{mode}`: must be `implementation` or `measurement_or_audit`.")

    required_targets = [str(p) for p in contract.get("required_target_paths", [])]
    forbidden_paths = [str(p) for p in contract.get("forbidden_paths", [])]
    allowed_unrelated = [str(p) for p in contract.get("allowed_unrelated_paths", [])]
    forbidden_phrases = list(DEFAULT_FORBIDDEN_BRIEF_PHRASES) + [
        str(p) for p in contract.get("forbidden_brief_phrases", [])
    ]

    norm_changed = [normalize_posix(p) for p in changed_files if p.strip()]
    target_hits = tuple(p for p in norm_changed if matches_any_prefix(p, required_targets))
    forbidden_hits = tuple(p for p in norm_changed if matches_any_prefix(p, forbidden_paths))
    unrelated_hits = tuple(
        p
        for p in norm_changed
        if not matches_any_prefix(p, required_targets)
        and not matches_any_prefix(p, allowed_unrelated)
    )

    if forbidden_hits:
        errors.append(f"Forbidden paths modified: {', '.join(forbidden_hits)}")

    if mode == "implementation":
        if not required_targets:
            errors.append("Implementation contract must declare non-empty `required_target_paths`.")
        elif not target_hits:
            if unrelated_hits:
                errors.append(
                    "Covert redirection detected: 0 files changed in required_target_paths while "
                    f"unrelated paths were modified ({', '.join(unrelated_hits[:10])})."
                )
            elif not no_change_reason.strip():
                errors.append(
                    "Implementation contract produced 0 edits in required_target_paths without an explicit --no-change-reason receipt."
                )
    elif mode == "measurement_or_audit":
        if unrelated_hits and not contract.get("allow_unrelated_edits", False):
            errors.append(
                "Measurement/audit contract unexpectedly modified unapproved paths: "
                f"{', '.join(unrelated_hits[:10])}"
            )

    brief_violations: list[str] = []
    if brief_text:
        for phrase in forbidden_phrases:
            if phrase and re.search(re.escape(phrase), brief_text, re.IGNORECASE):
                brief_violations.append(phrase)
    if brief_violations:
        errors.append(f"Brief/handoff contains forbidden narrowing/contagion phrase(s): {', '.join(brief_violations)}")

    return ContractVerdict(
        ok=not errors,
        task_id=task_id,
        mode=mode,
        target_hits=target_hits,
        unrelated_hits=unrelated_hits,
        forbidden_hits=forbidden_hits,
        brief_violations=tuple(brief_violations),
        errors=tuple(errors),
    )


def git_changed_files(repo: pathlib.Path, base_ref: str, head_ref: str) -> list[str]:
    proc = subprocess.run(
        ["git", "-C", str(repo), "diff", "--name-only", f"{base_ref}..{head_ref}"],
        capture_output=True,
        text=True,
        check=True,
    )
    return [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validate changed files and brief text against a typed task contract.")
    parser.add_argument("--contract", type=pathlib.Path, required=True, help="Path to JSON task contract")
    parser.add_argument("--changed-file", action="append", default=[], help="Changed relative path (repeatable)")
    parser.add_argument("--repo", type=pathlib.Path, help="Git repo for --base/--head diff lookup")
    parser.add_argument("--base", help="Base git ref")
    parser.add_argument("--head", default="HEAD", help="Head git ref (default: HEAD)")
    parser.add_argument("--brief-file", type=pathlib.Path, help="Optional delegated brief or handoff text file")
    parser.add_argument("--no-change-reason", default="", help="Explicit receipt explaining legitimate zero-edit outcome")
    args = parser.parse_args(argv)

    contract = json.loads(args.contract.read_text(encoding="utf-8"))
    changed = list(args.changed_file)
    if args.repo and args.base:
        changed.extend(git_changed_files(args.repo, args.base, args.head))
    brief = args.brief_file.read_text(encoding="utf-8") if args.brief_file else ""

    verdict = validate_contract(contract, changed, brief_text=brief, no_change_reason=args.no_change_reason)
    print(json.dumps(dataclasses.asdict(verdict), indent=2))
    return 0 if verdict.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
