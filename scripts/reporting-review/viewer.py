"""Standalone, script-free review of validated aggregate counts."""


from html import escape


_STYLE = """
* {box-sizing:border-box}
body {margin:0;color:var(--foreground,#1c292b);font:1rem/1.5 system-ui,sans-serif;
      font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
main {max-width:56rem;margin:auto;padding:clamp(1rem,4vw,2.4rem)}
header,section {padding-bottom:1.2rem}
section {padding-top:1.2rem;border-top:1px solid #87959780}
h1,h2,p,figure,dl,dd {margin:0}
h1,h2 {line-height:1.2;letter-spacing:-.03em}
h1 {font-size:clamp(1.7rem,5vw,2.45rem)}
h2 {font-size:1.3rem}
p,details {margin-top:.65rem}
small {display:block;font-weight:650;font-size:.78rem;letter-spacing:.09em;
       text-transform:uppercase;margin-bottom:.5rem}
figure {margin:1.15rem 0}
.bar {display:flex;gap:2px;height:1.35rem;border-radius:.28rem;overflow:hidden}
.met {--ink:var(--chart-1,#087765)}
.missed {--ink:var(--chart-2,#994332)}
.open {--ink:var(--chart-3,#90640a)}
.bar span, .legend dt:before {background:var(--ink)}
.bar .open,.legend .open dt:before {background:repeating-linear-gradient(120deg,
    var(--ink) 0 4px,transparent 4px 6px)}
dl {display:grid;grid-template-columns:repeat(3,1fr);gap:1rem;margin-top:.85rem}
dt {font-size:.9rem;font-weight:550}
.legend dt:before {content:"";display:inline-block;width:.8rem;height:.8rem;
                    margin-right:.4rem;border-radius:2px}
dd {font-size:1.45rem;font-weight:650;letter-spacing:-.025em}
dd span {font-size:.9rem;font-weight:400;letter-spacing:0}
.note {border-left:3px solid var(--chart-3,#90640a);padding-left:.85rem}
.metrics {grid-template-columns:1fr 1fr;padding:.9rem 0;border-block:1px solid #87959780}
summary {cursor:pointer;font-weight:600;padding:.45rem 0}
summary:focus-visible {outline:3px solid currentColor;outline-offset:3px}
details {font-size:.93rem}
@media(max-width:38rem) {
  dl,.metrics {grid-template-columns:1fr;gap:.45rem}
  .legend div {display:flex;align-items:center;justify-content:space-between;gap:.5rem}
  .legend dd {font-size:1.1rem}
}
@media print {
  main {padding:0} body {color:black;font-size:10pt}
  figure,.metrics,details {break-inside:avoid}
  details::details-content {content-visibility:visible}
  details > * {display:block}
  .bar,.legend {-webkit-print-color-adjust:exact;print-color-adjust:exact}
}
"""


def _count(value):
    if type(value) is not int or value < 0:
        raise ValueError("expected a nonnegative count")
    return f"{value:,}"


def percentage(rate):
    if rate is None:
        return "Undefined"
    if type(rate) not in (int, float) or not 0 <= rate <= 1:
        raise ValueError("expected a rate between zero and one")
    rounded = f"{rate:.2%}"
    if rate > 0 and rounded == "0.00%":
        return "<0.01%"
    if rate < 1 and rounded == "100.00%":
        return ">99.99%"
    return rounded


def _percent(rate):
    return escape(percentage(rate))


def describe_misses(release):
    """Describe interval misses, including for older version 1 payloads."""
    keys = ("missed_both", "missed_vme_only", "missed_me_only")
    if not any(key in release for key in keys):
        return "The breakdown of interval misses is unavailable."
    both, vme, me = (_count(release.get(key)) for key in keys)
    return (f"Interval misses by limit: both {both}, VME only {vme}, ME only {me}. "
            "“Only” means the interval showed a miss for one limit. "
            "The other limit may be met or undecided.")


def _outcomes(release):
    scored = release["scored"]
    rows = (
        ("met", "Met both", release["passed"]),
        ("missed", "Missed at least one", release["failed"]),
        ("open", "Undecided", release["undecided"]),
    )
    segments, labels = [], []
    for kind, title, count in rows:
        number = _count(count)
        share = ""
        if scored:
            share = f" <span>{_percent(count / scored)}</span>"
            if count:
                segments.append(f'<span class="{kind}" style="flex:{count}"></span>')
        labels.append(f'<div class="{kind}"><dt>{title}</dt><dd>{number}{share}</dd></div>')
    bar = ('<div class="bar" aria-hidden="true">' + "".join(segments) + "</div>"
           if scored else "<p>No scored reports. Outcome shares are undefined.</p>")
    return f"""<figure aria-label="Outcomes among scored reports">{bar}
<dl class="legend">{''.join(labels)}</dl></figure>"""


def _repeat_section(data):
    pairs = _count(data["pairs"])
    flags = _count(data["conflicts"])
    ceiling = _count(data["record_ceiling"])
    observed = data["repeated_pairs"]
    if observed is None:
        low = _count(data["repeated_pairs_min"])
        high = _count(data["repeated_pairs_max"])
        minimum = _percent(data["repeat_conflict_rate_min"])
        maximum = _percent(data["repeat_conflict_rate_max"])
        rate = minimum
        if data["repeat_conflict_rate_min"] != data["repeat_conflict_rate_max"]:
            rate = f"{minimum} to {maximum}"
        label = "Among repeated pairs · conditional bounds"
        explanation = f"""<p><strong>Repeated pairs could number {low} to {high}.</strong>
No histogram was supplied. The release omits the repeat count. These bounds assume each conflict requires multiple records.
The rate applies only when at least one pair repeats.</p>"""
        formula = f"""<p>Each pair needs one record. Each repeated pair needs at least
one extra record, and each conflict requires a repeated pair.</p>
<p>Minimum repeated pairs = conflicts = {flags}.<br>
Maximum repeated pairs = min({pairs}, {ceiling} − {pairs}) = {high}.</p>"""
        if data["repeated_pairs_max"]:
            positive = _count(max(1, data["repeated_pairs_min"]))
            formula += f"""<p>Lowest possible rate = {flags} ÷ {high} = {minimum}.<br>
Highest possible rate = {flags} ÷ {positive} = {maximum}.</p>"""
    else:
        count = _count(observed)
        records = _count(data["retained_records"])
        rate = _percent(data["repeat_conflict_rate"])
        label = "Among repeated pairs · supplied histogram"
        explanation = f"""<p><strong>{count} repeated pairs</strong> across a total of
<strong>{records} retained records</strong>. The supplied histogram matches the pair
and conflict totals and fits within the record ceiling. It must cover the same population.</p>"""
        formula = """<p>Count each pair with two or more records once. To count retained
records, multiply each record multiplicity by its pair count and sum the products.</p>"""
        if observed:
            formula += f"<p>Rate among repeated pairs = {flags} ÷ {count} = {rate}.</p>"
    if not data["repeated_pairs_max"]:
        explanation += "<p>No pairs repeat, so the repeat rate is undefined.</p>"
    all_rate = _percent(data["all_pair_rate"])
    return f"""<section>
<h2>Disagreement across records</h2>
<p><strong>{flags} of {pairs} pairs</strong> carry a conflict flag.
A flag alone does not establish a lab error. Repeated records may come from the same test.</p>
<dl class="metrics">
<div><dt>Across all pairs</dt><dd>{all_rate}</dd></div>
<div><dt>{label}</dt><dd>{rate}</dd></div>
</dl>
{explanation}
<details><summary>How the denominators work</summary>
<p>The all-pair rate includes pairs with just one record.
The repeat rate uses the same conflict count and only pairs with multiple records.
The record ceiling of {ceiling} is an upper limit on retained records.</p>
{formula}
</details></section>"""


def render_html(payload) -> str:
    """Render a validated version 1 payload without external resources."""
    release = payload["release"]
    revision = _count(release["revision"])
    reports = _count(release["reports"])
    scored = _count(release["scored"])
    excluded = _count(release["reports"] - release["scored"])
    nominal = _count(release["nominal"])
    return f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>GRM research review · Revision {revision}</title>
<style>{_STYLE}</style></head>
<body><main>
<header><small>GRM · Revision {revision} · Research only</small>
<h1>Genomic Resistance Mapping</h1>
<p><strong>{scored} of {reports} reports</strong> had both error rates available.
Reports without a lineage result: {excluded}. These reports are outside the undecided count.</p></header>
<section>
<h2>Did the best learner meet both research limits on the lineage split?</h2>
<p>The limits are 1.5% for very major errors (VME) and 3% for major errors (ME).
The chart uses exact 95% intervals for the {scored} scored reports.</p>
{_outcomes(release)}
<p>{describe_misses(release)}</p>
<p class="note"><strong>Point estimates alone met both limits in {nominal} reports.</strong>
This count overlaps the chart categories. It leaves out uncertainty and cannot confirm a pass.</p>
<details><summary>How uncertainty affects the result</summary>
<p>Both upper bounds must be at or below their limits to show a pass.
A lower bound above either limit shows a miss. All other scored reports remain undecided.
These criteria assess research results and do not establish clinical suitability.</p>
</details></section>
{_repeat_section(payload["repeats"])}
</main></body></html>"""
