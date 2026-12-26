"""Print a review of the published aggregate results."""

import argparse
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))

from release import read_release
from repeat_counts import summarize_repeats
from viewer import render_html


def percentage(rate):
    return "unavailable" if rate is None else f"{rate:.2%}"


def render_text(payload):
    release = payload["release"]
    repeats = payload["repeats"]
    lines = [
        f"Best learner, lineage split (revision {release['revision']})",
        f"Coverage: {release['scored']} of {release['reports']} reports scored.",
        f"{release['nominal']} reports met both limits by point estimate alone.",
        f"Exact 95% intervals: {release['passed']} confirmed passes, "
        f"{release['failed']} failed, and {release['undecided']} undecided among scored reports.",
        f"Conflicts: {repeats['conflicts']} of {repeats['pairs']} pairs "
        f"({percentage(repeats['all_pair_rate'])} across all pairs).",
        f"Record ceiling: {repeats['record_ceiling']}.",
    ]
    if repeats["repeated_pairs"] is None:
        lines.extend([
            "The release omits the repeat count. Bounds assume that every conflict requires repeated records.",
            f"Repeated pairs: {repeats['repeated_pairs_min']} to {repeats['repeated_pairs_max']}.",
            "Conflict rate among repeated pairs (conditional bounds): "
            f"{percentage(repeats['repeat_conflict_rate_min'])} to "
            f"{percentage(repeats['repeat_conflict_rate_max'])}.",
        ])
    else:
        lines.extend([
            f"Supplied histogram: {repeats['retained_records']} retained records, "
            f"{repeats['repeated_pairs']} repeated pairs.",
            "Conflict rate among repeated pairs (from supplied counts): "
            f"{percentage(repeats['repeat_conflict_rate'])}.",
        ])
    lines.extend([
        "The histogram must come from the same population as the reported pairs.",
        "Conflicts do not establish lab error. Repeated records do not establish independent retests.",
    ])
    return "\n".join(lines)


def build_payload(histogram):
    release = read_release(ROOT)
    counts = release["pairs"], release["conflicts"], release["record_ceiling"]
    if histogram is None:
        repeats = summarize_repeats(*counts)
    else:
        with histogram.open(encoding="ascii", newline="") as stream:
            repeats = summarize_repeats(*counts, histogram=stream)
    return {"schema_version": 1, "release": release, "repeats": repeats}


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(2, "Invalid arguments. See --help for usage.\n")


def main():
    parser = Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--format", choices=("text", "json", "html"), default="text")
    parser.add_argument("--histogram", type=Path, metavar="FILE",
                        help="ASCII CSV of record counts from the same population")
    args = parser.parse_args()
    try:
        payload = build_payload(args.histogram)
        encoded = json.dumps(payload, allow_nan=False)
        if args.format == "html":
            output = render_html(payload)
        elif args.format == "text":
            output = render_text(payload)
        else:
            output = encoded
        sys.stdout.buffer.write((output + '\n').encode('utf-8'))
    except (OSError, ValueError, OverflowError):
        print("Cannot produce report. Check the release files and any supplied histogram.",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
