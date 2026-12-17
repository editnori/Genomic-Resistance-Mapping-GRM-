"""Zero-ID export sanitization and strict verification for public JSON/Markdown reports."""

from __future__ import annotations

from collections import Counter
import math
import re
from typing import Any

# Patterns matching sample, run, study, assembly, and portal isolate identifiers
# that must never appear in shareable zero-ID public reports.
# Uses alphanumeric boundaries (?<![A-Za-z0-9])/(?![A-Za-z0-9]) rather than \b
# so identifiers glued to underscores (e.g. "cohort_SAMN...") are also caught.
_FORBIDDEN_ID_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("biosample", re.compile(r"(?<![A-Za-z0-9])SAM[NED]A?\d{5,}(?![A-Za-z0-9])", re.IGNORECASE)),
    ("sra_ena_run_or_sample", re.compile(r"(?<![A-Za-z0-9])[SED]R[RSXP]\d{5,}(?![A-Za-z0-9])", re.IGNORECASE)),
    ("bioproject", re.compile(r"(?<![A-Za-z0-9])PRJ[NED][A-Z]\d{3,}(?![A-Za-z0-9])", re.IGNORECASE)),
    ("assembly_accession", re.compile(r"(?<![A-Za-z0-9])GC[AF]_\d{6,}(?:\.\d+)?(?![A-Za-z0-9])", re.IGNORECASE)),
    # BV-BRC / PATRIC portal genome IDs:
    # - 3..7 digit taxon ID with 3..6 digit suffix (e.g. 562.12345), OR
    # - 5..7 digit taxon ID with 1..6 digit suffix (e.g. 990001.11) to avoid
    #   colliding with ordinary decimal measurements like 340.5 or 99.12.
    (
        "bvbrc_genome_id",
        re.compile(
            r"(?<![A-Za-z0-9])(?<!\d\.)(?<!GC[AF]_)(?:\d{3,7}\.\d{3,6}|\d{5,7}\.\d{1,6})(?![A-Za-z0-9]|\.\d)",
            re.IGNORECASE,
        ),
    ),
)

# Short-suffix portal genome IDs (e.g. 562.11 or 1280.4) recognized when paired
# with portal/genome/isolate text context (including Markdown wrappers, lists,
# blockquotes, fenced code blocks, and pipe tables) or identifier field names.
_PORTAL_ID_CORE = r"(?<![A-Za-z0-9])(?<!\d\.)(?<!GC[AF]_)\d{3,7}\.\d{1,6}(?![A-Za-z0-9]|\.\d)"
_STRICT_PORTAL_FIELD_ID_RE = re.compile(_PORTAL_ID_CORE, re.IGNORECASE)
_CONTEXTUAL_LABEL_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    r"portal(?:[\s_-]+genomes?)?(?:[\s_-]*ids?)?|"
    r"genomes?(?:[\s_-]*ids?)?|"
    r"bv[\s_-]*brc(?:[\s_-]*(?:genomes?[\s_-]*)?ids?)?|"
    r"patric(?:[\s_-]*(?:genomes?[\s_-]*)?ids?)?|"
    r"isolates?(?:[\s_-]*ids?)?|"
    r"samples?(?:[\s_-]*ids?)?|"
    r"strains?(?:[\s_-]*ids?)?|"
    r"accessions?"
    r")(?![A-Za-z0-9])",
    re.IGNORECASE,
)
_CONTEXTUAL_ITEM_RE = re.compile(
    r"(?:"
    r"SAM[NED]A?\d{5,}(?![A-Za-z0-9])|"
    r"[SED]R[RSXP]\d{5,}(?![A-Za-z0-9])|"
    r"PRJ[NED][A-Z]\d{3,}(?![A-Za-z0-9])|"
    r"GC[AF]_\d{6,}(?:\.\d+)?(?![A-Za-z0-9])|"
    r"\[REDACTED_ID\]|"
    + _PORTAL_ID_CORE
    + r")",
    re.IGNORECASE,
)
_EMPHASIS_WRAP_RE = re.compile(r"['\"`*_~]+")
_HORIZ_SPACE_RE = re.compile(r"[ \t]+")
_LINE_GAP_RE = re.compile(r"[ \t]*(?:\r?\n(?:[ \t]*>)*[ \t]*)+")
_ANY_GAP_RE = re.compile(r"[ \t]*(?:\r?\n(?:[ \t]*>)*[ \t]*)+|[ \t]+")
_LABEL_DELIM_RE = re.compile(r"[:=|]|#+")
_SETEXT_UNDERLINE_RE = re.compile(r"(?:={3,}|-{3,})[ \t]*(?=\r?\n)")
_FENCE_OPEN_RE = re.compile(r"(`{3,}|~{3,})[^\r\n]*(?=\r?\n)")
_LIST_MARKER_RE = re.compile(
    r"(?:(?:[-*+]|~(?=[ \t])|\d+[.)])[ \t]+|:[ \t]*)(?:\[[ xX]\][ \t]+)?"
)
_OPEN_WRAP_RE = re.compile(r"(?:['\"`*_~\(\{<]|\[(?!REDACTED_ID\]))+")
_CLOSE_WRAP_RE = re.compile(r"(?:[ \t]*['\"`*_~\)\]\}>])+")
_PUNCT_SEP_RE = re.compile(r"[,;/]")
_CONJ_WORD_RE = re.compile(r"(?:and|or)(?![A-Za-z0-9])", re.IGNORECASE)
_MD_TABLE_QUOTE_PREFIX_RE = re.compile(r"^(?:[ \t]*>[ \t]*)*[ \t]*")
_MD_TABLE_SEP_CELL_RE = re.compile(r"^:?-+:?$")
_MD_HEADER_STRIP_RE = re.compile(r"^[\s'\"`*_~:#=]+|[\s'\"`*_~:#=]+$")
_ID_SUFFIX_ATTACHED_RE = re.compile(r"(?<=[A-Za-z0-9])ID(s?)(?=$|[^A-Za-z0-9])")
_ID_SUFFIX_SEPARATE_RE = re.compile(r"(?<![A-Za-z0-9])ID(s?)(?=$|[^A-Za-z0-9])")
_CAMEL_ACRONYM_RE = re.compile(r"([A-Z]+)([A-Z][a-z])")
_CAMEL_BOUNDARY_RE = re.compile(r"([a-z0-9])([A-Z])")
_BV_BRC_NORMALIZE_RE = re.compile(r"(?:^|_)bv_brc(?=$|_)")
_PORTAL_ID_FIELD_NAMES = frozenset(
    {
        "portal",
        "portals",
        "portal_id",
        "portal_ids",
        "portal_genome",
        "portal_genomes",
        "portal_genome_id",
        "portal_genome_ids",
        "genome",
        "genomes",
        "genome_id",
        "genome_ids",
        "bvbrc",
        "bvbrc_id",
        "bvbrc_ids",
        "bvbrc_genome",
        "bvbrc_genome_id",
        "bvbrc_genome_ids",
        "patric",
        "patric_id",
        "patric_ids",
        "patric_genome",
        "patric_genome_id",
        "patric_genome_ids",
        "isolate",
        "isolates",
        "isolate_id",
        "isolate_ids",
        "sample",
        "samples",
        "sample_id",
        "sample_ids",
        "strain",
        "strains",
        "strain_id",
        "strain_ids",
        "accession",
        "accessions",
    }
)

REDACTED_TOKEN = "[REDACTED_ID]"


class ZeroIdViolationError(ValueError):
    """Raised when a strict zero-ID check detects forbidden accession/sample strings.

    Never embeds raw matched identifier values in its exception message so
    rejected accessions cannot leak into stderr or logs.
    """

    def __init__(self, findings: list[tuple[str, str]]) -> None:
        counts = Counter(kind for kind, _ in findings)
        self.total_matches: int = len(findings)
        self.match_counts: dict[str, int] = dict(sorted(counts.items()))
        self.kinds: tuple[str, ...] = tuple(sorted(counts))
        summary = ", ".join(f"{kind}={cnt}" for kind, cnt in self.match_counts.items())
        super().__init__(
            f"zero-ID export violation ({self.total_matches} matches): {summary}"
        )


def _normalize_field_name(field_name: str) -> str:
    s = field_name.strip()
    s = _ID_SUFFIX_ATTACHED_RE.sub(r"_id\1", s)
    s = _ID_SUFFIX_SEPARATE_RE.sub(r"id\1", s)
    s = _CAMEL_ACRONYM_RE.sub(r"\1_\2", s)
    s = _CAMEL_BOUNDARY_RE.sub(r"\1_\2", s)
    low = re.sub(r"[\s\-]+", "_", s).lower().strip("_")
    low = re.sub(r"_+", "_", low)
    low = _BV_BRC_NORMALIZE_RE.sub(
        lambda m: "_bvbrc" if m.group(0).startswith("_") else "bvbrc", low
    )
    return low


def _is_portal_id_field(field_name: str | None) -> bool:
    if not field_name:
        return False
    low = _normalize_field_name(field_name)
    return (
        low in _PORTAL_ID_FIELD_NAMES
        or low.endswith(
            (
                "_genome_id",
                "_genome_ids",
                "_portal_id",
                "_portal_ids",
                "_bvbrc_id",
                "_bvbrc_ids",
                "_patric_id",
                "_patric_ids",
                "_isolate_id",
                "_isolate_ids",
                "_sample_id",
                "_sample_ids",
                "_strain_id",
                "_strain_ids",
            )
        )
    )


def _numeric_portal_id_text(obj: Any, field_name: str | None) -> str | None:
    """Return string form if ``obj`` is a finite numeric value inside an ID field."""
    if not _is_portal_id_field(field_name):
        return None
    if isinstance(obj, bool) or not isinstance(obj, (int, float)):
        return None
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return str(obj)


def _match_md_link_dest(text: str, pos: int, end: int) -> tuple[int, int] | None:
    """Match a Markdown inline ``(...)`` (with balanced parens) or reference ``[...]`` target."""
    if pos >= end:
        return None
    if text[pos] == "(":
        depth = 0
        i = pos
        in_angle = False
        in_quote: str | None = None
        while i < end:
            ch = text[i]
            if ch == "\\" and i + 1 < end and text[i + 1] not in "\r\n":
                i += 2
                continue
            if ch in "\r\n":
                if text[i : i + 2] == "\r\n":
                    i += 2
                else:
                    i += 1
                if i < end and text[i] in "\r\n":
                    return None
                continue
            if in_angle:
                if ch == ">":
                    in_angle = False
                i += 1
                continue
            if in_quote is not None:
                if ch == in_quote:
                    in_quote = None
                i += 1
                continue
            if ch == "<" and depth == 1 and all(c in " \t\r\n" for c in text[pos + 1 : i]):
                in_angle = True
            elif ch in ('"', "'") and depth == 1 and i > pos + 1 and text[i - 1] in " \t\r\n":
                in_quote = ch
            elif ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
                if depth == 0:
                    return (pos, i + 1)
            i += 1
        return None
    if text[pos] == "[":
        i = pos + 1
        while i < end:
            ch = text[i]
            if ch == "\\" and i + 1 < end and text[i + 1] not in "\r\n":
                i += 2
                continue
            if ch in "\r\n[":
                return None
            if ch == "]":
                return (pos, i + 1)
            i += 1
        return None
    return None


def _md_link_url_span(text: str, start: int, end: int) -> tuple[int, int]:
    """Return ``(url_start, url_end)`` inside a Markdown ``(...)`` destination, excluding any title."""
    i = start
    while i < end and text[i] in " \t\r\n":
        i += 1
    if i >= end:
        return i, i
    if text[i] == "<":
        j = i + 1
        while j < end:
            ch = text[j]
            if ch == "\\" and j + 1 < end and text[j + 1] not in "\r\n":
                j += 2
                continue
            if ch == ">":
                return i + 1, j
            j += 1
        return i + 1, end
    j = i
    while j < end and text[j] not in " \t\r\n":
        j += 1
    return i, j


def _unwrap_md_header_text(raw_header: str) -> str:
    """Strip Markdown wrappers, punctuation, and linked-header targets from a table column name."""
    hdr = _MD_HEADER_STRIP_RE.sub("", raw_header)
    while hdr.startswith("["):
        close_br = -1
        i = 1
        while i < len(hdr):
            if hdr[i] == "\\" and i + 1 < len(hdr):
                i += 2
                continue
            if hdr[i] == "]":
                close_br = i
                break
            i += 1
        if close_br == -1:
            break
        dest = _match_md_link_dest(hdr, close_br + 1, len(hdr))
        if dest is None or dest[1] != len(hdr):
            break
        hdr = _MD_HEADER_STRIP_RE.sub("", hdr[1:close_br])
    return hdr


def _split_md_table_cells(line: str, line_offset: int) -> list[tuple[int, int]] | None:
    """Return ``(start, end)`` absolute text offsets for cells in a Markdown pipe-table row."""
    quote_match = _MD_TABLE_QUOTE_PREFIX_RE.match(line)
    body_start = quote_match.end() if quote_match else 0
    body_end = len(line)
    while body_end > body_start and line[body_end - 1] in "\r\n \t":
        body_end -= 1
    body = line[body_start:body_end]
    if "|" not in body:
        return None
    pipes: list[int] = []
    for idx, ch in enumerate(body):
        if ch == "|":
            bs = 0
            k = idx - 1
            while k >= 0 and body[k] == "\\":
                bs += 1
                k -= 1
            if bs % 2 == 0:
                pipes.append(idx)
    if not pipes:
        return None
    bounds = [-1, *pipes, len(body)]
    cells = [(bounds[i] + 1, bounds[i + 1]) for i in range(len(bounds) - 1)]
    if pipes[0] == 0:
        cells = cells[1:]
    if pipes[-1] == len(body) - 1:
        cells = cells[:-1]
    if not cells:
        return None
    base = line_offset + body_start
    return [(base + s, base + e) for s, e in cells]


def _scan_markdown_table_portal_spans(text: str) -> list[tuple[int, int]]:
    """Find short portal IDs inside columns of Markdown pipe tables whose header is an ID label."""
    spans: list[tuple[int, int]] = []
    lines: list[tuple[int, str]] = []
    offset = 0
    for line in text.splitlines(keepends=True):
        lines.append((offset, line))
        offset += len(line)

    i = 0
    while i + 1 < len(lines):
        hdr_cells = _split_md_table_cells(lines[i][1], lines[i][0])
        sep_cells = _split_md_table_cells(lines[i + 1][1], lines[i + 1][0])
        if (
            hdr_cells is not None
            and sep_cells is not None
            and len(hdr_cells) == len(sep_cells)
            and all(
                _MD_TABLE_SEP_CELL_RE.match(text[s:e].strip()) is not None
                for s, e in sep_cells
            )
        ):
            portal_cols: list[int] = []
            for col_idx, (hs, he) in enumerate(hdr_cells):
                hdr_text = _unwrap_md_header_text(text[hs:he])
                if _is_portal_id_field(hdr_text) or (
                    _CONTEXTUAL_LABEL_RE.fullmatch(hdr_text) is not None
                ):
                    portal_cols.append(col_idx)
            row_i = i + 2
            while row_i < len(lines):
                row_cells = _split_md_table_cells(lines[row_i][1], lines[row_i][0])
                if row_cells is None:
                    break
                for col_idx in portal_cols:
                    if col_idx < len(row_cells):
                        cs, ce = row_cells[col_idx]
                        for id_m in _STRICT_PORTAL_FIELD_ID_RE.finditer(text, cs, ce):
                            spans.append(id_m.span())
                row_i += 1
            i = row_i
        else:
            i += 1
    return spans


def _consume_prefix_to_first_item(
    text: str, pos: int, end: int
) -> tuple[int, int, bool, int, bool] | None:
    """Advance from the end of a contextual portal label to its first list/value item."""
    saw_boundary = False
    at_line_start = False
    in_fence = False
    consumed_list_marker = False
    bracket_depth = 0
    scan_end = end

    em = _EMPHASIS_WRAP_RE.match(text, pos, scan_end)
    if em:
        pos = em.end()
    if pos < scan_end and text[pos] == "]":
        ld = _match_md_link_dest(text, pos + 1, scan_end)
        if ld is not None:
            pos = ld[1]
            em_link = _EMPHASIS_WRAP_RE.match(text, pos, scan_end)
            if em_link:
                pos = em_link.end()
    sp = _HORIZ_SPACE_RE.match(text, pos, scan_end)
    if sp:
        pos = sp.end()
        saw_boundary = True

    dm = _LABEL_DELIM_RE.match(text, pos, scan_end)
    if dm:
        pos = dm.end()
        saw_boundary = True
        em2 = _EMPHASIS_WRAP_RE.match(text, pos, scan_end)
        if em2:
            pos = em2.end()

    while pos < scan_end:
        prev = pos
        lg = _LINE_GAP_RE.match(text, pos, scan_end)
        if lg:
            pos = lg.end()
            saw_boundary = True
            at_line_start = True
            if not in_fence:
                su = _SETEXT_UNDERLINE_RE.match(text, pos, scan_end)
                if su:
                    pos = su.end()
                    continue
                fo = _FENCE_OPEN_RE.match(text, pos, scan_end)
                if fo:
                    fence_tok = fo.group(1)
                    fence_char = fence_tok[0]
                    fence_len = len(fence_tok)
                    pos = fo.end()
                    in_fence = True
                    close_re = re.compile(
                        rf"\r?\n(?:[ \t]*>)*[ \t]*{re.escape(fence_char)}{{{fence_len},}}[ \t]*(?=\r?\n|$)"
                    )
                    cm = close_re.search(text, pos, end)
                    if cm:
                        scan_end = cm.start()
                    continue
        hs = _HORIZ_SPACE_RE.match(text, pos, scan_end)
        if hs:
            pos = hs.end()
            saw_boundary = True
        if at_line_start and not consumed_list_marker:
            lm = _LIST_MARKER_RE.match(text, pos, scan_end)
            if lm:
                pos = lm.end()
                consumed_list_marker = True
                saw_boundary = True
                at_line_start = False
                continue
        ow = _OPEN_WRAP_RE.match(text, pos, scan_end)
        if ow and (saw_boundary or any(ch in "([<{" for ch in ow.group(0))):
            bracket_depth += sum(1 for ch in ow.group(0) if ch in "([{")
            pos = ow.end()
            saw_boundary = True
            at_line_start = False
            continue
        if pos == prev:
            break

    if not saw_boundary:
        return None
    return pos, scan_end, in_fence, bracket_depth, consumed_list_marker


def _consume_after_separator(
    text: str, pos: int, end: int, *, crossed_nl: bool, bracket_depth: int
) -> tuple[int, int]:
    """Consume whitespace, blockquotes, optional list markers, and opening wrappers after a separator."""
    at_line_start = crossed_nl
    consumed_marker = False
    while pos < end:
        prev = pos
        lg = _LINE_GAP_RE.match(text, pos, end)
        if lg:
            pos = lg.end()
            at_line_start = True
        hs = _HORIZ_SPACE_RE.match(text, pos, end)
        if hs:
            pos = hs.end()
        if at_line_start and not consumed_marker:
            lm = _LIST_MARKER_RE.match(text, pos, end)
            if lm:
                pos = lm.end()
                consumed_marker = True
                at_line_start = False
                continue
        ow = _OPEN_WRAP_RE.match(text, pos, end)
        if ow:
            bracket_depth += sum(1 for ch in ow.group(0) if ch in "([{")
            pos = ow.end()
            at_line_start = False
            continue
        if pos == prev:
            break
    return pos, bracket_depth


def _consume_item_separator(
    text: str,
    pos: int,
    end: int,
    *,
    in_fence: bool,
    bracket_depth: int,
    in_list_items: bool,
    extra_spans: list[tuple[int, int]] | None = None,
) -> tuple[int, int, bool] | None:
    """Advance past closing wrappers, optional Markdown link targets, and a valid list separator."""
    item_end = pos
    while pos < end:
        cw = _CLOSE_WRAP_RE.match(text, pos, end)
        if cw:
            closed_text = cw.group(0)
            bracket_depth = max(
                0, bracket_depth - sum(1 for ch in closed_text if ch in ")]}")
            )
            pos = cw.end()
            if closed_text.endswith("]"):
                ld = _match_md_link_dest(text, pos, end)
                if ld is not None:
                    ld_start, ld_end = ld
                    if extra_spans is not None and text[ld_start] == "(":
                        url_start, url_end = _md_link_url_span(
                            text, ld_start + 1, ld_end - 1
                        )
                        for id_m in _STRICT_PORTAL_FIELD_ID_RE.finditer(
                            text, url_start, url_end
                        ):
                            extra_spans.append(id_m.span())
                    pos = ld_end
                    continue
        break

    # 1. Punctuation separator: ',', ';', '/' (optionally followed by 'and'/'or'/'&' across lines)
    p1 = pos
    g1 = _ANY_GAP_RE.match(text, p1, end)
    if g1:
        p1 = g1.end()
    if p1 < end and _PUNCT_SEP_RE.match(text, p1, end):
        p1 += 1
        crossed_nl = False
        p_after = p1
        g2 = _ANY_GAP_RE.match(text, p_after, end)
        if g2:
            p_after = g2.end()
            crossed_nl = "\n" in g2.group(0)
        mc = _CONJ_WORD_RE.match(text, p_after, end)
        if mc:
            p1 = mc.end()
            crossed_nl = False
        elif p_after < end and text[p_after] == "&":
            p1 = p_after + 1
            crossed_nl = False
        next_pos, next_depth = _consume_after_separator(
            text, p1, end, crossed_nl=crossed_nl, bracket_depth=bracket_depth
        )
        return next_pos, next_depth, in_list_items

    # 2. Standalone conjunction separator: 'and', 'or', '&'
    p2 = pos
    g_conj = _ANY_GAP_RE.match(text, p2, end)
    had_gap = g_conj is not None
    if g_conj:
        p2 = g_conj.end()
    mc2 = _CONJ_WORD_RE.match(text, p2, end) if (had_gap or pos > item_end) else None
    if mc2:
        after_conj = mc2.end()
        if _ANY_GAP_RE.match(text, after_conj, end) or _OPEN_WRAP_RE.match(text, after_conj, end):
            next_pos, next_depth = _consume_after_separator(
                text, after_conj, end, crossed_nl=False, bracket_depth=bracket_depth
            )
            return next_pos, next_depth, in_list_items
    elif p2 < end and text[p2] == "&":
        next_pos, next_depth = _consume_after_separator(
            text, p2 + 1, end, crossed_nl=False, bracket_depth=bracket_depth
        )
        return next_pos, next_depth, in_list_items

    # 3. Newline-based list continuation (bullets, ordered lists, checkboxes, or next-line items)
    ml = _LINE_GAP_RE.match(text, pos, end)
    if ml:
        nl_count = ml.group(0).count("\n")
        p3 = ml.end()
        lm = _LIST_MARKER_RE.match(text, p3, end)
        if lm:
            next_pos, next_depth = _consume_after_separator(
                text, lm.end(), end, crossed_nl=False, bracket_depth=bracket_depth
            )
            return next_pos, next_depth, True
        if nl_count == 1 or in_fence or bracket_depth > 0:
            next_pos, next_depth = _consume_after_separator(
                text, p3, end, crossed_nl=False, bracket_depth=bracket_depth
            )
            return next_pos, next_depth, in_list_items

    # 4. Annotated bullet/ordered list item: skip same-line trailing note only if the
    #    next list line starts with another list marker (never crossing non-list paragraphs).
    if in_list_items:
        eol = text.find("\n", pos, end)
        if eol != -1:
            line_start = eol - 1 if eol > pos and text[eol - 1] == "\r" else eol
            ml_next = _LINE_GAP_RE.match(text, line_start, end)
            if ml_next:
                lm_next = _LIST_MARKER_RE.match(text, ml_next.end(), end)
                if lm_next:
                    next_pos, next_depth = _consume_after_separator(
                        text, lm_next.end(), end, crossed_nl=False, bracket_depth=bracket_depth
                    )
                    return next_pos, next_depth, True

    # 5. Horizontal whitespace-separated items inside a fenced code block
    if in_fence:
        mh = _HORIZ_SPACE_RE.match(text, pos, end)
        if mh:
            next_pos, next_depth = _consume_after_separator(
                text, mh.end(), end, crossed_nl=False, bracket_depth=bracket_depth
            )
            return next_pos, next_depth, in_list_items

    return None


def _scan_labeled_portal_spans(text: str) -> list[tuple[int, int]]:
    """Find short portal IDs in labeled inline/multiline values, lists, quotes, and fences."""
    spans: list[tuple[int, int]] = []
    text_len = len(text)
    for label_m in _CONTEXTUAL_LABEL_RE.finditer(text):
        prefix = _consume_prefix_to_first_item(text, label_m.end(), text_len)
        if prefix is None:
            continue
        pos, scan_end, in_fence, bracket_depth, in_list_items = prefix
        while pos < scan_end:
            item_m = _CONTEXTUAL_ITEM_RE.match(text, pos, scan_end)
            if item_m is None:
                break
            item_start, item_end = item_m.span()
            if _STRICT_PORTAL_FIELD_ID_RE.fullmatch(text, item_start, item_end) is not None:
                spans.append((item_start, item_end))
            sep = _consume_item_separator(
                text,
                item_end,
                scan_end,
                in_fence=in_fence,
                bracket_depth=bracket_depth,
                in_list_items=in_list_items,
                extra_spans=spans,
            )
            if sep is None:
                break
            next_pos, bracket_depth, in_list_items = sep
            if next_pos <= item_end:
                break
            pos = next_pos
    return spans


def _has_overlapping_span(
    spans: list[tuple[str, int, int]], start: int, end: int
) -> bool:
    return any(not (end <= s or start >= e) for _, s, e in spans)


def _find_all_forbidden_spans(
    text: str, *, field_name: str | None = None
) -> list[tuple[str, int, int]]:
    """Return non-overlapping ``(kind, start, end)`` spans of all forbidden IDs in ``text``."""
    spans: list[tuple[str, int, int]] = []
    for kind, pattern in _FORBIDDEN_ID_PATTERNS:
        for match in pattern.finditer(text):
            s, e = match.span()
            if not _has_overlapping_span(spans, s, e):
                spans.append((kind, s, e))
    for s, e in _scan_labeled_portal_spans(text):
        if not _has_overlapping_span(spans, s, e):
            spans.append(("bvbrc_genome_id", s, e))
    for s, e in _scan_markdown_table_portal_spans(text):
        if not _has_overlapping_span(spans, s, e):
            spans.append(("bvbrc_genome_id", s, e))
    if _is_portal_id_field(field_name):
        for match in _STRICT_PORTAL_FIELD_ID_RE.finditer(text):
            s, e = match.span()
            if not _has_overlapping_span(spans, s, e):
                spans.append(("bvbrc_genome_id", s, e))
    spans.sort(key=lambda item: (item[1], item[2]))
    return spans


def find_forbidden_ids(text: str, *, field_name: str | None = None) -> list[tuple[str, str]]:
    """Return all ``(kind, matched_token)`` forbidden identifier occurrences in ``text``."""
    return [
        (kind, text[s:e])
        for kind, s, e in _find_all_forbidden_spans(text, field_name=field_name)
    ]


def sanitize_text(
    text: str,
    *,
    replacement: str = REDACTED_TOKEN,
    field_name: str | None = None,
) -> str:
    """Replace every forbidden BioSample/SRA/BioProject/assembly/genome ID in ``text``."""
    spans = _find_all_forbidden_spans(text, field_name=field_name)
    if not spans:
        return text
    parts: list[str] = []
    cursor = 0
    for _, s, e in spans:
        parts.append(text[cursor:s])
        parts.append(replacement)
        cursor = e
    parts.append(text[cursor:])
    return "".join(parts)


def sanitize_payload(
    obj: Any,
    *,
    replacement: str = REDACTED_TOKEN,
    _field_name: str | None = None,
) -> Any:
    """Recursively sanitize every string key and value inside a JSON-compatible object.

    Raises :class:`ValueError` if two distinct dictionary keys sanitize to the
    same key (preventing silent record loss).
    """
    if isinstance(obj, str):
        return sanitize_text(obj, replacement=replacement, field_name=_field_name)
    num_text = _numeric_portal_id_text(obj, _field_name)
    if num_text is not None and find_forbidden_ids(num_text, field_name=_field_name):
        return replacement
    if isinstance(obj, list):
        return [
            sanitize_payload(item, replacement=replacement, _field_name=_field_name)
            for item in obj
        ]
    if isinstance(obj, tuple):
        return [
            sanitize_payload(item, replacement=replacement, _field_name=_field_name)
            for item in obj
        ]
    if isinstance(obj, dict):
        out: dict[str, Any] = {}
        for k, v in obj.items():
            raw_key = str(k)
            clean_key = sanitize_text(raw_key, replacement=replacement)
            if clean_key in out:
                raise ValueError(
                    "zero-ID sanitization key collision: distinct dictionary keys "
                    "redacted to the same output key; anonymize keys before exporting"
                )
            out[clean_key] = sanitize_payload(
                v, replacement=replacement, _field_name=raw_key
            )
        return out
    return obj


def _collect_payload_findings(
    obj: Any,
    out: list[tuple[str, str]],
    *,
    field_name: str | None = None,
) -> None:
    if isinstance(obj, str):
        out.extend(find_forbidden_ids(obj, field_name=field_name))
    elif (num_text := _numeric_portal_id_text(obj, field_name)) is not None:
        out.extend(find_forbidden_ids(num_text, field_name=field_name))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            key_str = str(k)
            out.extend(find_forbidden_ids(key_str))
            _collect_payload_findings(v, out, field_name=key_str)
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            _collect_payload_findings(item, out, field_name=field_name)


def assert_zero_id_payload(obj: Any) -> None:
    """Fail closed with :class:`ZeroIdViolationError` if ``obj`` contains forbidden IDs.

    Walks decoded keys and values directly rather than scanning JSON-escaped
    text so Unicode escapes cannot obscure identifier boundaries.
    """
    findings: list[tuple[str, str]] = []
    _collect_payload_findings(obj, findings)
    if findings:
        raise ZeroIdViolationError(findings)


def render_zero_id_markdown(report: dict[str, Any]) -> str:
    """Render a sanitized zero-ID Markdown summary from an audit report dictionary."""
    safe = sanitize_payload(report)
    cohort = safe.get("cohort", "unnamed_cohort")
    lines = [
        f"# Raw-Read Triage Audit: {cohort}",
        "",
    ]

    if "tmp_smx_ratio_mix" in safe and safe["tmp_smx_ratio_mix"] is not None:
        tm = safe["tmp_smx_ratio_mix"]
        lines.append("## TMP-SMX 1:19 Ratio/Unit Guard")
        lines.append(f"- Detected: `{tm.get('detected', False)}`")
        for w in tm.get("warnings", []):
            lines.append(f"- Warning: {w}")
        lines.append("")

    if "study_concentration" in safe and safe["study_concentration"] is not None:
        sc = safe["study_concentration"]
        lines.append("## Study Concentration & Host Balance Guard")
        lines.append(
            f"- Top-1 study case share: `{sc.get('top1_study_case_fraction', 0.0) * 100.0:.1f}%`; "
            f"shared-study case overlap: `{sc.get('case_control_study_overlap_fraction', 0.0) * 100.0:.1f}%`"
        )
        for w in sc.get("warnings", []):
            lines.append(f"- Warning: {w}")
        lines.append("")

    if "plasmid_triage" in safe:
        pt = safe["plasmid_triage"]
        n_conf = sum(1 for r in pt if r.get("state") == "confirmed_dropped_plasmid")
        n_trace = sum(1 for r in pt if r.get("state") == "trace_plasmid_review_flag")
        n_abs = sum(1 for r in pt if r.get("state") == "absent")
        lines.append("## Two-Tier Plasmid Triage")
        lines.append(
            f"- Confirmed dropped plasmid: `{n_conf}`; Trace review flag: `{n_trace}`; Absent: `{n_abs}`"
        )
        lines.append("")

    if "rrna_gate" in safe and safe["rrna_gate"] is not None:
        rg = safe["rrna_gate"]
        lines.append("## Drug-Gated rRNA Filter")
        lines.append(
            f"- Drug: `{rg.get('drug')}` (ribosomal=`{rg.get('drug_is_ribosomal')}`); "
            f"eligible calls: `{len(rg.get('eligible_calls', []))}`"
        )
        lines.append("")

    if "association_scan" in safe and safe["association_scan"] is not None:
        sc_a = safe["association_scan"]
        lines.append("## Association Scan (BH FDR < 0.05 + Reverse Null Check)")
        lines.append(
            f"- Forward FDR < `{sc_a.get('fdr_threshold')}`: `{sc_a.get('n_forward_fdr_significant')}`; "
            f"Reverse-control FDR < `{sc_a.get('fdr_threshold')}`: `{sc_a.get('n_reverse_ctrl_fdr_significant')}`; "
            f"Null-inflation warning: `{sc_a.get('reverse_null_inflation_warning')}`"
        )
        lines.append("")

    rendered = "\n".join(lines).rstrip() + "\n"
    assert_zero_id_payload(rendered)
    return rendered
