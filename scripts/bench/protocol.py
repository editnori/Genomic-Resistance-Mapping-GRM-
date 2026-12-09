"""Two-mode AMR benchmark protocol, 4-tier registry, and strict guards.

Implements:
- Adapter manifest, drug map, and 4-tier species-support registry loaders
  validated directly against src/drugs.rs.
- Canonical genome_calls.jsonl record validation.
- grm-fold-file-v1 validation (matching src/learn/foldfile.rs).
- External deduplicated cohort validation (selection_role: evaluation_only).
- Time-split provenance enforcement (pins_before_cutoff vs
  retrospective_modern_db), taking release dates strictly from manifest pins.
- Repository-root output path refusal for ID-holding writers.
"""

from __future__ import annotations

import csv
import datetime
import functools
import hashlib
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from scripts.bench.vocab import DRUGS_RS, REPO_ROOT, DrugVocabulary, load_vocabulary

BENCH_DIR = Path(__file__).resolve().parent
ADAPTERS_DIR = BENCH_DIR / "adapters"
C3_LISTS_TSV = REPO_ROOT / "scripts" / "c3-inputs" / "lists.tsv"
REV14_DATASETS_TSV = REPO_ROOT / "reference" / "tie-rule" / "datasets.tsv"
REFIT_NOT_M_TSV = REPO_ROOT / "reference" / "refit-result" / "page-c8-datasets.tsv"

ADAPTER_SCHEMA_VERSION = "grm-bench-adapter-v1"
RESULT_FORMAT = "grm-bench-result-v1"
FOLD_FILE_FORMAT = "grm-fold-file-v1"
EXTERNAL_COHORT_FORMAT = "grm-external-cohort-v1"
EVALUATION_REVISION = 14

MODE_PRETRAINED = "pretrained"
MODE_TRAINABLE = "trainable"
VALID_MODES = frozenset({MODE_PRETRAINED, MODE_TRAINABLE})

COMPARISON_END_TO_END = "end_to_end_pipeline"
COMPARISON_FIXED_LEARNER = "fixed_learner_representation"
VALID_COMPARISON_KINDS = frozenset({COMPARISON_END_TO_END, COMPARISON_FIXED_LEARNER})

TIER_SUPPORTED_PRIMARY = "supported_primary"
TIER_SUPPORTED_UNGRADED = "supported_ungraded"
TIER_PROXY_CLASS = "proxy_class"
TIER_UNSUPPORTED = "unsupported"
VALID_SUPPORT_TIERS = frozenset({
    TIER_SUPPORTED_PRIMARY,
    TIER_SUPPORTED_UNGRADED,
    TIER_PROXY_CLASS,
    TIER_UNSUPPORTED,
})

VALID_CALLS = frozenset({"R", "S", "I", "no_call", "failure", "unsupported"})
BINARY_CALLS = frozenset({"R", "S"})
VALID_MAP_KINDS = frozenset({"exact", "combination", "proxy_class"})
VALID_BOOTSTRAP_UNITS = frozenset({"species", "lineage"})

TIME_PROVENANCE_PINS_BEFORE_CUTOFF = "pins_before_cutoff"
TIME_PROVENANCE_RETRO_MODERN_DB = "retrospective_modern_db"
TIME_PROVENANCE_RETRO_SAME_DB = "retrospective_same_db"
TIME_PROVENANCE_EXTERNAL_RETRO = "external_retrospective"
VALID_TIME_PROVENANCES = frozenset({
    TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
    TIME_PROVENANCE_RETRO_MODERN_DB,
    TIME_PROVENANCE_RETRO_SAME_DB,
    TIME_PROVENANCE_EXTERNAL_RETRO,
})

SELECTION_ROLE_EVAL_ONLY = "evaluation_only"
SELECTION_ROLE_INTERNAL_CV = "internal_cv"
VALID_SELECTION_ROLES = frozenset({SELECTION_ROLE_EVAL_ONLY, SELECTION_ROLE_INTERNAL_CV})

PRETRAINED_TOOLS = (
    "amrfinderplus",
    "resfinder_pointfinder",
    "card_rgi",
    "staramr",
    "kleborate",
    "tbprofiler",
    "mykrobe",
)
TRAINABLE_TOOLS = (
    "xgboost",
    "lightgbm",
    "elasticnet",
)
NO_EXECUTOR_TOOLS = (
    "kover",
)
ALL_TOOLS = PRETRAINED_TOOLS + TRAINABLE_TOOLS
ALL_ADAPTER_REGISTRIES = PRETRAINED_TOOLS + TRAINABLE_TOOLS + NO_EXECUTOR_TOOLS

DRAWN_SCHEMES = frozenset({"random", "lineage"})
SCHEME_RE = re.compile(r"^[a-z0-9-]{1,48}$")
SPECIES_SLUG_RE = re.compile(r"^[a-z]+_[a-z]+$")
ISO_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
SHA256_HEX_RE = re.compile(r"^[0-9a-f]{64}$")

FOLD_FILE_KEYS = frozenset({"format", "dataset", "scheme", "test", "train", "unused"})
GENOME_CALL_REQUIRED_KEYS = frozenset({"genome_id", "species_slug", "reading", "tool_drug", "call"})
GENOME_CALL_ALLOWED_KEYS = GENOME_CALL_REQUIRED_KEYS | frozenset({"score", "reason"})

MANIFEST_REQUIRED_KEYS = frozenset({
    "schema_version",
    "tool",
    "display_name",
    "mode",
    "comparison_kind",
    "input_format",
    "primary_reading",
    "readings",
    "i_handling",
    "genotype_to_drug_rule",
    "software_pin",
    "database_pin",
    "bootstrap_cluster_unit",
    "species_scope",
    "supports_scores",
})

DRUG_MAP_COLUMNS = ["tool_drug", "canonical_drug", "map_kind", "notes"]
SPECIES_SUPPORT_COLUMNS = [
    "species_slug",
    "canonical_drug",
    "support_tier",
    "tool_drugs",
    "unsupported_reason",
    "notes",
]


class BenchError(Exception):
    """Raised when an adapter, input, provenance, or hygiene contract fails."""


def require(cond: bool, message: str) -> None:
    if not cond:
        raise BenchError(message)


def holds_listed_id(value: Any, listed_ids: Any) -> bool:
    """True when `value` is text that, as written or as its repr, holds a non-empty listed ID, or holds the ID's own
    repr spelling without its quotes (an ID with a tab, written with a backslash and `t`), so a stop prints
    `redacted` in its place."""
    if not isinstance(value, str):
        return False
    text = str.__str__(value)
    rendered = repr(text)
    return any(gid in text or gid in rendered or str.__repr__(gid)[1:-1] in text for gid in listed_ids if gid)


def shown_shape(value: Any) -> str:
    """A caller's value as a stop prints it where the value itself must not show: its type name, with its length
    when it is text."""
    return type(value).__name__ + (f" of length {len(str.__str__(value))}" if isinstance(value, str) else "")


def shown_value(value: Any, listed_ids: Any, *, quoted: bool = True) -> str:
    """A caller's value as a stop prints it: its type name when it is not text, `redacted` when it holds a listed
    ID, and otherwise the text, quoted when `quoted` is set."""
    if not isinstance(value, str):
        return type(value).__name__
    if holds_listed_id(value, listed_ids):
        return "redacted"
    text = str.__str__(value)
    return repr(text) if quoted else text


# The most I-record IDs `read_i_record_ids` reads from 1 argument: about 8 times the 125,020 known genome IDs.
MAX_I_RECORD_IDS = 1_000_000


def _id_texts(gid: Any) -> list[str]:
    """The text a name can hold for 1 I-record ID. Bytes and a bytearray give their UTF-8 text, a byte that is not
    UTF-8 kept as the surrogate escape Python's file-name decoding gives it, and their printed form `b'...'`, which
    an f-string writes; any other value gives the text `str` gives it."""
    if isinstance(gid, (bytes, bytearray)):
        return [bytes(gid).decode("utf-8", "surrogateescape"), str(gid)]
    return [str(gid)]


def read_i_record_ids(i_record_genome_ids: Any) -> tuple[Any, list[str]]:
    """Read a caller's I-record IDs once, before the first stop that names the dataset: give back the argument to
    pass on, and the IDs as text, which a stop reads to print `redacted` in place of a name that holds one.

    Text is 1 ID, read whole, and passes on as given, and so are bytes and a bytearray. Any other iterable is read
    once into a list, which passes on, so a generator still gives every ID. Bytes, as the argument or as an item,
    list as `_id_texts` gives them. The read stops past MAX_I_RECORD_IDS IDs with a stop that prints no ID, and an
    error the iterable raises passes on as it is. None and a value that is not iterable pass on as given and list
    nothing, so each meets the same checks as before."""
    if isinstance(i_record_genome_ids, str):
        return i_record_genome_ids, [i_record_genome_ids]
    if isinstance(i_record_genome_ids, (bytes, bytearray)):
        return i_record_genome_ids, _id_texts(i_record_genome_ids)
    try:
        items = iter(i_record_genome_ids)
    except TypeError:
        return i_record_genome_ids, []
    # `zip` draws from the range first, so it stops 1 ID past the cap and never draws from the argument again.
    read = [gid for _, gid in zip(range(MAX_I_RECORD_IDS + 1), items)]
    require(len(read) <= MAX_I_RECORD_IDS, f"i_record_genome_ids lists more than {MAX_I_RECORD_IDS:,} IDs")
    return read, [text for gid in read for text in _id_texts(gid)]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    """Deterministic UTF-8 JSON bytes with sorted keys and ASCII escapes."""
    text = json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    return text.encode("utf-8")


def parse_iso_date(name: str, val: Any) -> datetime.date:
    """Parse a strict YYYY-MM-DD calendar date using datetime.date.fromisoformat.

    A stop gives the field name and the value's type, with its length when it is text, and never the value."""
    shape = shown_shape(val)
    require(
        isinstance(val, str) and bool(ISO_DATE_RE.fullmatch(val)),
        f"{name} must be YYYY-MM-DD, got {shape}",
    )
    try:
        return datetime.date.fromisoformat(val)
    except ValueError:
        pass
    # The parser's own error can quote the value, so the stop is raised after its block and keeps no link to it.
    raise BenchError(f"{name} is not a real calendar date: got {shape}")


def refuse_repo_path(path: Path | str, purpose: str) -> Path:
    """Resolve `path` and refuse if it lies inside the repository root."""
    resolved = Path(path).resolve()
    repo_root = REPO_ROOT.resolve()
    require(
        resolved != repo_root and repo_root not in resolved.parents,
        f"refused: {purpose} cannot be written inside the repository root ({repo_root})",
    )
    return resolved


@functools.lru_cache(maxsize=4)
def load_rev14_m_registry(
    rev14_tsv: Path = REV14_DATASETS_TSV,
    refit_not_m_tsv: Path = REFIT_NOT_M_TSV,
    c3_lists_tsv: Path = C3_LISTS_TSV,
) -> tuple[frozenset[str], frozenset[str]]:
    """Load all 274 revision-14 datasets and all 36 held M datasets from committed tables.

    The 274 revision-14 datasets come from `reference/tie-rule/datasets.tsv`.
    The 238 non-M datasets come from `reference/refit-result/page-c8-datasets.tsv`
    (verified by `reference/refit-result/gates.txt`: the exact 238 datasets of
    the label count's table that are not M). Their complement gives all 36 held M
    datasets: the 35 in lineage set L marked `in_M = 1` in
    `scripts/c3-inputs/lists.tsv` plus `staphylococcus_aureus__vancomycin` (the
    1 held M dataset outside L). Cross-checks exact agreement across all 268
    datasets listed in `scripts/c3-inputs/lists.tsv`.
    """
    require(rev14_tsv.is_file(), f"missing rev14 dataset table: {rev14_tsv}")
    require(refit_not_m_tsv.is_file(), f"missing refit non-M dataset table: {refit_not_m_tsv}")
    require(c3_lists_tsv.is_file(), f"missing C3 M dataset list: {c3_lists_tsv}")

    with rev14_tsv.open("r", encoding="utf-8", newline="") as fh:
        all_274 = frozenset(row["dataset"] for row in csv.DictReader(fh, delimiter="\t") if row.get("dataset"))
    with refit_not_m_tsv.open("r", encoding="utf-8", newline="") as fh:
        not_m_238 = frozenset(row["dataset"] for row in csv.DictReader(fh, delimiter="\t") if row.get("dataset"))
    require(not_m_238 <= all_274, "refit non-M table names dataset(s) outside rev14 dataset list")
    m_36 = all_274 - not_m_238

    with c3_lists_tsv.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ds = row["dataset"]
            require(ds in all_274, f"C3 lists.tsv names unknown dataset: {ds}")
            c3_in_m = row.get("in_M") == "1"
            require(
                (ds in m_36) == c3_in_m,
                f"M-mark mismatch between refit complement and C3 lists.tsv for {ds}",
            )
    return all_274, m_36


def load_m_datasets(lists_tsv: Path | None = None) -> frozenset[str]:
    """Return all 36 committed M dataset IDs (or those marked in_M == '1' in a custom TSV)."""
    if lists_tsv is None:
        _, m_36 = load_rev14_m_registry()
        return m_36
    require(lists_tsv.is_file(), f"missing M dataset list: {lists_tsv}")
    out: set[str] = set()
    with lists_tsv.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("in_M") == "1":
                out.add(row["dataset"])
    return frozenset(out)


def normalize_dataset_name(name: str) -> str:
    """Normalize a dataset name by trimming spaces, lowercasing, and folding underscore runs."""
    return re.sub(r"_+", "_", name.strip().lower())


def resolve_dataset_in_m(dataset: str, explicit_in_m: bool | None = None, *, listed_ids: Any = ()) -> bool:
    """Resolve and check a dataset's M mark against the committed 274-dataset table.

    For any dataset present in the committed revision-14 registry (274 datasets:
    36 held M datasets and 238 non-M datasets):
    - If `explicit_in_m` is None (unset), returns the table's mark (True for
      the 36 held M datasets, False for the 238 non-M datasets).
    - If `explicit_in_m` is explicitly passed and differs from the table's mark
      (either False on any of the 36 held M datasets or True on any of the 238
      non-M datasets), raises ValueError refusing the conflicting mark.
    - If `explicit_in_m` matches the table's mark, returns that mark.

    For any dataset not equal to a committed name in the 274-dataset registry:
    - If its normalized form (`normalize_dataset_name`: trim spaces, lowercase,
      fold runs of underscores) matches any of the 36 held M datasets, raises
      ValueError even when `explicit_in_m` is True or False (near-miss held M
      names must match the committed name exactly).
    - Otherwise requires an explicit boolean `explicit_in_m` (True or False) and
      returns it as given; refuses None with BenchError and any non-bool with
      ValueError.

    A stop prints `redacted` in place of a caller's name or value that holds one
    of `listed_ids`, and a type name in place of a value that is not text.
    """
    if not isinstance(dataset, str):
        raise ValueError(f"dataset must be str, got {type(dataset).__name__}")
    if explicit_in_m is not None and not isinstance(explicit_in_m, bool):
        raise ValueError(
            f"{shown_value(dataset, listed_ids, quoted=False)}: in_m must be bool or None, "
            f"got {shown_value(explicit_in_m, listed_ids)}"
        )
    all_274, m_36 = load_rev14_m_registry()
    if dataset in all_274:
        table_in_m = dataset in m_36
        if explicit_in_m is not None and explicit_in_m != table_in_m:
            raise ValueError(
                f"refused: dataset {dataset!r} has committed rev14 M mark in_m={table_in_m}, "
                f"conflicting with caller in_m={explicit_in_m}"
            )
        return table_in_m
    norm_ds = normalize_dataset_name(dataset)
    m_by_norm = {normalize_dataset_name(ds): ds for ds in m_36}
    if norm_ds in m_by_norm:
        committed = m_by_norm[norm_ds]
        shown = shown_value(dataset, listed_ids)
        raise ValueError(
            f"refused: dataset {shown} is a near-miss of held M dataset {committed!r}; "
            f"held M dataset names must match the committed name exactly"
        )
    if explicit_in_m is None:
        shown = shown_value(dataset, listed_ids)
        raise BenchError(
            f"refused: dataset {shown} is outside the committed rev14 M-mark table (274 datasets); "
            f"caller must explicitly state in_m=True or in_m=False"
        )
    return explicit_in_m


# ------------------------------------------------------------------ adapter registry


@dataclass(frozen=True)
class DrugMapEntry:
    tool_drug: str
    canonical_drug: str
    map_kind: str
    notes: str


@dataclass(frozen=True)
class SupportEntry:
    species_slug: str
    canonical_drug: str
    support_tier: str
    tool_drugs: tuple[str, ...]
    unsupported_reason: str
    notes: str


@dataclass(frozen=True)
class AdapterSpec:
    tool: str
    adapter_dir: Path
    manifest: dict[str, Any]
    drug_map: tuple[DrugMapEntry, ...]
    species_support: dict[tuple[str, str], SupportEntry]
    manifest_sha256: str
    drug_map_sha256: str
    species_support_sha256: str

    @property
    def mode(self) -> str:
        return self.manifest["mode"]

    @property
    def comparison_kind(self) -> str:
        return self.manifest["comparison_kind"]

    @property
    def primary_reading(self) -> str:
        return self.manifest["primary_reading"]

    @property
    def bootstrap_cluster_unit(self) -> str:
        return self.manifest["bootstrap_cluster_unit"]

    @property
    def executor_available(self) -> bool:
        return bool(self.manifest.get("executor_available", True))

    def support_for(self, species_slug: str, canonical_drug: str) -> SupportEntry:
        """Return pre-committed support entry; unknown pairs are strictly unsupported."""
        entry = self.species_support.get((species_slug, canonical_drug))
        if entry is not None:
            return entry
        return SupportEntry(
            species_slug=species_slug,
            canonical_drug=canonical_drug,
            support_tier=TIER_UNSUPPORTED,
            tool_drugs=(),
            unsupported_reason="not_in_precommitted_support_registry",
            notes="Pair absent from pre-committed species_support.tsv; never mapped to S.",
        )

    def tool_drugs_for_canonical(self, canonical_drug: str) -> tuple[str, ...]:
        return tuple(sorted({e.tool_drug for e in self.drug_map if e.canonical_drug == canonical_drug}))


def validate_manifest(manifest: dict[str, Any], expected_tool: str | None = None) -> None:
    require(isinstance(manifest, dict), "manifest must be a JSON object")
    missing = MANIFEST_REQUIRED_KEYS - set(manifest)
    require(not missing, f"manifest missing required keys: {sorted(missing)}")
    require(
        manifest["schema_version"] == ADAPTER_SCHEMA_VERSION,
        f"manifest schema_version {manifest['schema_version']!r} != {ADAPTER_SCHEMA_VERSION!r}",
    )
    tool = manifest["tool"]
    require(isinstance(tool, str) and bool(re.fullmatch(r"[a-z0-9_]+", tool)), f"invalid tool name: {tool!r}")
    if expected_tool is not None:
        require(tool == expected_tool, f"manifest tool {tool!r} != directory {expected_tool!r}")
    require(manifest["mode"] in VALID_MODES, f"{tool}: invalid mode {manifest['mode']!r}")
    require(
        manifest["comparison_kind"] in VALID_COMPARISON_KINDS,
        f"{tool}: invalid comparison_kind {manifest['comparison_kind']!r}",
    )
    require(
        manifest["bootstrap_cluster_unit"] in VALID_BOOTSTRAP_UNITS,
        f"{tool}: invalid bootstrap_cluster_unit {manifest['bootstrap_cluster_unit']!r}",
    )
    readings = manifest["readings"]
    require(
        isinstance(readings, list) and len(readings) >= 1 and all(isinstance(r, str) and r for r in readings),
        f"{tool}: readings must be a non-empty list of strings",
    )
    require(
        manifest["primary_reading"] in readings,
        f"{tool}: primary_reading {manifest['primary_reading']!r} not in readings",
    )
    i_hand = manifest["i_handling"]
    require(isinstance(i_hand, dict), f"{tool}: i_handling must be an object")
    require(
        isinstance(i_hand.get("tool_emits_intermediate"), bool),
        f"{tool}: i_handling.tool_emits_intermediate must be bool",
    )
    policy = i_hand.get("policy", "")
    require(
        isinstance(policy, str) and policy == "separate_count_never_map_to_s",
        f"{tool}: i_handling.policy must be 'separate_count_never_map_to_s', got {policy!r}",
    )
    require(
        isinstance(i_hand.get("description"), str) and len(i_hand["description"].strip()) >= 10,
        f"{tool}: i_handling.description must be a non-empty explanation",
    )
    rule = manifest["genotype_to_drug_rule"]
    require(
        isinstance(rule, str) and len(rule.strip()) >= 15,
        f"{tool}: genotype_to_drug_rule must be explicitly declared",
    )
    sw = manifest["software_pin"]
    require(
        isinstance(sw, dict)
        and isinstance(sw.get("package"), str)
        and bool(sw["package"])
        and isinstance(sw.get("version"), str)
        and bool(sw["version"]),
        f"{tool}: software_pin must specify package and version",
    )
    if sw.get("release_date") is not None:
        parse_iso_date(f"{tool}: software_pin.release_date", sw["release_date"])
    db = manifest["database_pin"]
    if manifest["mode"] == MODE_PRETRAINED:
        require(
            isinstance(db, dict)
            and isinstance(db.get("name"), str)
            and bool(db["name"])
            and isinstance(db.get("version"), str)
            and bool(db["version"]),
            f"{tool}: pretrained adapter database_pin must specify name and version",
        )
        if db.get("release_date") is not None:
            parse_iso_date(f"{tool}: database_pin.release_date", db["release_date"])
        db_sha = db.get("sha256")
        if db_sha is not None:
            require(
                isinstance(db_sha, str) and bool(SHA256_HEX_RE.fullmatch(db_sha)),
                f"{tool}: database_pin.sha256 must be null or 64-char lowercase hex",
            )
    else:
        require(db is None or isinstance(db, dict), f"{tool}: database_pin must be null or object")
        if isinstance(db, dict):
            if db.get("release_date") is not None:
                parse_iso_date(f"{tool}: database_pin.release_date", db["release_date"])
            db_sha = db.get("sha256")
            if db_sha is not None:
                require(
                    isinstance(db_sha, str) and bool(SHA256_HEX_RE.fullmatch(db_sha)),
                    f"{tool}: database_pin.sha256 must be null or 64-char lowercase hex",
                )
    wt = manifest.get("weights_pin")
    if wt is not None:
        require(isinstance(wt, dict), f"{tool}: weights_pin must be null or object")
        if wt.get("release_date") is not None:
            parse_iso_date(f"{tool}: weights_pin.release_date", wt["release_date"])
    if "executor_available" in manifest:
        require(isinstance(manifest["executor_available"], bool), f"{tool}: executor_available must be bool")
    require(isinstance(manifest["supports_scores"], bool), f"{tool}: supports_scores must be bool")


def _read_tsv(path: Path, expected_columns: list[str]) -> list[dict[str, str]]:
    require(path.is_file(), f"missing required TSV: {path}")
    raw = path.read_text(encoding="utf-8")
    require(raw.endswith("\n"), f"{path}: missing trailing newline")
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        require(header == expected_columns, f"{path}: header {header} != {expected_columns}")
        rows: list[dict[str, str]] = []
        for lineno, cells in enumerate(reader, 2):
            require(
                len(cells) == len(expected_columns),
                f"{path}:{lineno}: expected {len(expected_columns)} columns, got {len(cells)}",
            )
            rows.append(dict(zip(expected_columns, cells)))
    return rows


def load_adapter(
    tool: str,
    adapters_dir: Path = ADAPTERS_DIR,
    vocab: DrugVocabulary | None = None,
) -> AdapterSpec:
    """Load and strictly validate one adapter's manifest, drug_map, and species_support."""
    v = vocab if vocab is not None else load_vocabulary(DRUGS_RS)
    adir = Path(adapters_dir) / tool
    require(adir.is_dir(), f"adapter directory not found: {adir}")

    manifest_path = adir / "manifest.json"
    drug_map_path = adir / "drug_map.tsv"
    support_path = adir / "species_support.tsv"

    require(manifest_path.is_file(), f"{tool}: missing manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    validate_manifest(manifest, expected_tool=tool)

    dm_rows = _read_tsv(drug_map_path, DRUG_MAP_COLUMNS)
    require(len(dm_rows) > 0, f"{tool}: drug_map.tsv is empty")
    drug_entries: list[DrugMapEntry] = []
    seen_dm: set[tuple[str, str]] = set()
    dm_by_canonical: dict[str, set[str]] = {}
    for row in dm_rows:
        td = row["tool_drug"].strip()
        cd = row["canonical_drug"].strip()
        mk = row["map_kind"].strip()
        require(bool(td), f"{tool}: empty tool_drug in drug_map.tsv")
        require(
            v.is_canonical(cd),
            f"{tool}: drug_map.tsv canonical_drug {cd!r} is not valid in src/drugs.rs",
        )
        require(mk in VALID_MAP_KINDS, f"{tool}: invalid map_kind {mk!r} for {td} -> {cd}")
        key = (td, cd)
        require(key not in seen_dm, f"{tool}: duplicate (tool_drug, canonical_drug) {key} in drug_map.tsv")
        seen_dm.add(key)
        dm_by_canonical.setdefault(cd, set()).add(td)
        drug_entries.append(DrugMapEntry(tool_drug=td, canonical_drug=cd, map_kind=mk, notes=row["notes"].strip()))

    sp_rows = _read_tsv(support_path, SPECIES_SUPPORT_COLUMNS)
    require(len(sp_rows) > 0, f"{tool}: species_support.tsv is empty")
    support_map: dict[tuple[str, str], SupportEntry] = {}
    for row in sp_rows:
        sp = row["species_slug"].strip()
        cd = row["canonical_drug"].strip()
        tier = row["support_tier"].strip()
        td_raw = row["tool_drugs"].strip()
        reason = row["unsupported_reason"].strip()
        notes = row["notes"].strip()
        require(bool(SPECIES_SLUG_RE.fullmatch(sp)), f"{tool}: invalid species_slug {sp!r}")
        require(
            v.is_canonical(cd),
            f"{tool}: species_support.tsv canonical_drug {cd!r} is not valid in src/drugs.rs",
        )
        require(tier in VALID_SUPPORT_TIERS, f"{tool}: invalid support_tier {tier!r} for ({sp}, {cd})")
        key = (sp, cd)
        require(key not in support_map, f"{tool}: duplicate ({sp}, {cd}) in species_support.tsv")
        if tier == TIER_UNSUPPORTED:
            require(td_raw == "-", f"{tool}: unsupported ({sp}, {cd}) must have tool_drugs='-'")
            require(
                reason != "" and reason != "-",
                f"{tool}: unsupported ({sp}, {cd}) must declare a non-empty unsupported_reason",
            )
            tds: tuple[str, ...] = ()
        else:
            require(
                reason == "-",
                f"{tool}: supported/proxy ({sp}, {cd}) must have unsupported_reason='-'",
            )
            tds = tuple(t.strip() for t in td_raw.split(",") if t.strip())
            require(len(tds) >= 1 and td_raw != "-", f"{tool}: ({sp}, {cd}) missing tool_drugs")
            mapped_tds = dm_by_canonical.get(cd, set())
            for td in tds:
                require(
                    td in mapped_tds,
                    f"{tool}: ({sp}, {cd}) references tool_drug {td!r} not mapped to {cd!r} in drug_map.tsv",
                )
        support_map[key] = SupportEntry(
            species_slug=sp,
            canonical_drug=cd,
            support_tier=tier,
            tool_drugs=tds,
            unsupported_reason=reason,
            notes=notes,
        )

    return AdapterSpec(
        tool=tool,
        adapter_dir=adir,
        manifest=manifest,
        drug_map=tuple(drug_entries),
        species_support=support_map,
        manifest_sha256=sha256_file(manifest_path),
        drug_map_sha256=sha256_file(drug_map_path),
        species_support_sha256=sha256_file(support_path),
    )


def load_all_adapters(
    adapters_dir: Path = ADAPTERS_DIR,
    vocab: DrugVocabulary | None = None,
    *,
    include_no_executor: bool = True,
) -> dict[str, AdapterSpec]:
    v = vocab if vocab is not None else load_vocabulary(DRUGS_RS)
    tools = ALL_ADAPTER_REGISTRIES if include_no_executor else ALL_TOOLS
    return {tool: load_adapter(tool, adapters_dir=adapters_dir, vocab=v) for tool in tools}


# ------------------------------------------------------------------ genome_calls.jsonl validation


def validate_genome_call_record(record: dict[str, Any]) -> dict[str, Any]:
    """Validate one canonical genome_calls.jsonl record.

    Any field of a record can hold a genome ID, so a stop prints a count of unlisted keys, or a value's type with its
    length when it is text, and never a caller's value; the missing-keys and reason stops print committed words."""
    require(isinstance(record, dict), "genome_calls record must be a JSON object")
    keys = set(record)
    missing = GENOME_CALL_REQUIRED_KEYS - keys
    extra = keys - GENOME_CALL_ALLOWED_KEYS
    require(not missing, f"genome_calls record missing keys: {sorted(missing)}")
    require(not extra, f"genome_calls record has {len(extra)} unlisted key(s)")
    for k in ("genome_id", "species_slug", "reading", "tool_drug"):
        require(isinstance(record[k], str) and bool(record[k].strip()), f"genome_calls.{k} must be non-empty str")
    require(
        bool(SPECIES_SLUG_RE.fullmatch(record["species_slug"])),
        f"invalid species_slug: got {shown_shape(record['species_slug'])}",
    )
    call = record["call"]
    require(call in VALID_CALLS, f"invalid call: got {shown_shape(call)}; must be one of {sorted(VALID_CALLS)}")
    if "score" in record and record["score"] is not None:
        sc = record["score"]
        require(
            isinstance(sc, (int, float)) and not isinstance(sc, bool) and math.isfinite(float(sc)) and 0.0 <= float(sc) <= 1.0,
            f"genome_calls.score must be finite float in [0, 1], got {shown_shape(sc)}",
        )
    if "reason" in record and record["reason"] is not None:
        require(isinstance(record["reason"], str), "genome_calls.reason must be str or null")
    if call in ("no_call", "failure", "I", "unsupported"):
        require(
            isinstance(record.get("reason"), str) and bool(record["reason"].strip()),
            f"genome_calls record with call={call!r} must provide a non-empty reason",
        )
    return record


# ------------------------------------------------------------------ fold-file and external cohort


@dataclass(frozen=True)
class LoadedFoldFile:
    dataset: str
    scheme: str
    test: tuple[tuple[str, ...], ...]
    train: tuple[str, ...]
    unused: tuple[str, ...]
    sha256: str


def load_fold_file(
    path: Path | str,
    expected_dataset: str | None = None,
    sample_ids: list[str] | None = None,
    *,
    listed_ids: Any = (),
) -> LoadedFoldFile:
    """Parse and strictly validate a grm-fold-file-v1 file (mirroring src/learn/foldfile.rs).

    A stop that names a dataset prints `redacted` in place of a name that holds one of the file's genome IDs, of
    `sample_ids`, or of `listed_ids`: the caller's I-record IDs as text, read for these name checks alone and never
    counted as members of the cohort. A stop before the genome lists are read names the file as `fold file` and
    never prints its path, its text, an unknown field's name, or a format or scheme that fails its check; it gives a
    count, a committed field name, or the value's type and length."""
    p = Path(path)
    raw = p.read_bytes()
    digest = sha256_bytes(raw)
    parse_error = ""
    try:
        doc = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        parse_error = type(exc).__name__
    # The parser's own error quotes the file's text, so the stop is raised after its block and keeps no link to it.
    require(not parse_error, f"fold file: parse error: {parse_error}")
    require(isinstance(doc, dict), "fold file: root must be an object")
    extra = set(doc) - FOLD_FILE_KEYS
    missing = FOLD_FILE_KEYS - set(doc)
    require(not extra, f"fold file: {len(extra)} unknown field(s)")
    require(not missing, f"fold file: missing fields {sorted(missing)}")
    require(
        doc["format"] == FOLD_FILE_FORMAT,
        f"fold file format must be {FOLD_FILE_FORMAT!r}, got {shown_shape(doc['format'])}",
    )
    scheme = doc["scheme"]
    require(
        isinstance(scheme, str) and bool(SCHEME_RE.fullmatch(scheme)),
        f"fold file scheme must be 1 to 48 lowercase letters, digits and hyphens, got {shown_shape(scheme)}",
    )
    require(
        scheme not in DRAWN_SCHEMES,
        f"fold file scheme {scheme!r} conflicts with drawn split name",
    )
    test_folds = doc["test"]
    require(isinstance(test_folds, list) and len(test_folds) >= 1, "fold file has no test fold")
    for idx, fold_ids in enumerate(test_folds):
        require(
            isinstance(fold_ids, list) and len(fold_ids) >= 1 and all(isinstance(g, str) and g for g in fold_ids),
            f"fold file test fold {idx} is empty or invalid",
        )
    for key in ("train", "unused"):
        require(
            isinstance(doc[key], list) and all(isinstance(g, str) and g for g in doc[key]),
            f"fold file {key} must be a list of genome ids",
        )
    dataset = doc["dataset"]
    require(isinstance(dataset, str) and bool(dataset), "fold file dataset must be non-empty")
    all_listed: list[str] = [g for fold_ids in test_folds for g in fold_ids] + list(doc["train"]) + list(doc["unused"])
    ids = all_listed + ([] if sample_ids is None else [str(g) for g in sample_ids]) + [str(g) for g in listed_ids]
    shown = shown_value(dataset, ids, quoted=False)
    if expected_dataset is not None:
        require(
            dataset == expected_dataset,
            f"fold file is for dataset {shown_value(dataset, ids)}, not {shown_value(expected_dataset, ids)}",
        )
    require(len(set(all_listed)) == len(all_listed), "fold file lists a genome twice")
    if sample_ids is not None:
        require(len(set(sample_ids)) == len(sample_ids), f"{shown}: duplicate sample id in cohort")
        cohort_set = set(sample_ids)
        listed_set = set(all_listed)
        foreign = listed_set - cohort_set
        require(not foreign, f"fold file names {len(foreign)} genome(s) outside cohort {shown}")
        absent = cohort_set - listed_set
        require(not absent, f"fold file leaves out {len(absent)} sample(s) of cohort {shown}")
    return LoadedFoldFile(
        dataset=dataset,
        scheme=scheme,
        test=tuple(tuple(f) for f in test_folds),
        train=tuple(doc["train"]),
        unused=tuple(doc["unused"]),
        sha256=digest,
    )


def validate_external_cohort(cohort: dict[str, Any], *, allow_selection: bool = False) -> dict[str, Any]:
    """Validate an external deduplicated cohort descriptor.

    External validation cohorts MUST declare selection_role == 'evaluation_only',
    and any attempt to use them for tuning or model/tool selection is refused.

    A stop that prints the cohort's format, selection role, species or antibiotic prints `redacted` in place of a
    value that holds one of the cohort's samples, and only the value's type name when the samples are not a
    non-empty list.
    """
    require(isinstance(cohort, dict), "external cohort must be a JSON object")
    samples = cohort.get("samples")
    listed = [str(g) for g in samples] if isinstance(samples, list) else []

    def shown(value: Any) -> str:
        return shown_value(value, listed) if listed else type(value).__name__

    require(
        cohort.get("format") == EXTERNAL_COHORT_FORMAT,
        f"external cohort format {shown(cohort.get('format'))} != {EXTERNAL_COHORT_FORMAT!r}",
    )
    role = cohort.get("selection_role")
    require(
        role == SELECTION_ROLE_EVAL_ONLY,
        f"external validation cohort must declare selection_role={SELECTION_ROLE_EVAL_ONLY!r}, got {shown(role)}",
    )
    require(
        not allow_selection,
        "external validation cohorts have selection_role='evaluation_only' and cannot be used for tuning or model/tool selection",
    )
    cohort_name = cohort.get("cohort_name")
    require(isinstance(cohort_name, str) and bool(cohort_name.strip()), "missing cohort_name")
    require(
        cohort_name == cohort_name.strip(),
        "external cohort cohort_name must not have leading or trailing whitespace",
    )
    require(isinstance(cohort.get("dataset"), str) and bool(cohort["dataset"].strip()), "missing dataset")
    sp = cohort.get("species_slug")
    require(isinstance(sp, str) and bool(SPECIES_SLUG_RE.fullmatch(sp)), f"invalid species_slug {shown(sp)}")
    ab = cohort.get("antibiotic")
    vocab = load_vocabulary(DRUGS_RS)
    require(
        isinstance(ab, str) and vocab.is_canonical(ab),
        f"external cohort antibiotic {shown(ab)} not in src/drugs.rs",
    )
    require(cohort.get("deduplicated") is True, "external cohort must declare deduplicated=true")
    resistant = cohort.get("resistant")
    require(
        isinstance(samples, list) and len(samples) >= 1 and all(isinstance(g, str) and g for g in samples),
        "external cohort samples must be a non-empty list of genome ids",
    )
    require(len(set(samples)) == len(samples), "external cohort contains duplicate genome ids")
    require(
        isinstance(resistant, list) and len(resistant) == len(samples) and all(isinstance(y, bool) for y in resistant),
        "external cohort resistant labels must be one bool per sample",
    )
    if "lineage" in cohort and cohort["lineage"] is not None:
        lin = cohort["lineage"]
        require(
            isinstance(lin, list) and len(lin) == len(samples) and all(isinstance(x, (int, str)) for x in lin),
            "external cohort lineage must align 1:1 with samples",
        )
    return cohort


def assert_selection_allowed(selection_role: str, purpose: str) -> None:
    """Refuse any model/tool/threshold selection or tuning on an evaluation_only cohort."""
    require(selection_role in VALID_SELECTION_ROLES, f"unknown selection_role {selection_role!r}")
    if selection_role == SELECTION_ROLE_EVAL_ONLY:
        raise BenchError(
            f"refused: {purpose} is forbidden on selection_role={SELECTION_ROLE_EVAL_ONLY!r} cohorts"
        )


# ------------------------------------------------------------------ time-split provenance


def reject_caller_pin_date_overrides(time_provenance: dict[str, Any]) -> None:
    """Refuse any attempt to override manifest release dates from caller or CLI arguments."""
    for key in ("software_release_date", "database_release_date", "weights_release_date"):
        if key in time_provenance and time_provenance[key] is not None:
            raise BenchError(
                f"refused: {key} must come strictly from adapter manifest pins, not caller or CLI overrides"
            )


def validate_time_provenance(
    *,
    split_scheme: str,
    declared_label: str,
    fold_cutoff_date: str | None = None,
    software_release_date: str | None = None,
    database_release_date: str | None = None,
    weights_release_date: str | None = None,
    training_labels_max_date: str | None = None,
    mode: str = MODE_PRETRAINED,
    is_bvbrc_insertion_time_split: bool = False,
) -> dict[str, Any]:
    """Enforce strict time-split provenance labeling.

    - If `is_bvbrc_insertion_time_split` is True, `fold_cutoff_date` must be a
      valid calendar ISO date YYYY-MM-DD in both modes (checked before any
      label check).
    - For a pretrained tool on a BV-BRC insertion-date time split, an undated
      or post-cutoff database or software release counts as modern, and weights
      count as modern only when dated after `fold_cutoff_date`; any modern pin
      requires `retrospective_modern_db`.
    - `pins_before_cutoff` (never labeled prospective) requires all 5 dates
      (`fold_cutoff_date`, `software_release_date`, `database_release_date`,
      `weights_release_date`, `training_labels_max_date`) to be valid calendar
      ISO dates on or before `fold_cutoff_date`.
    """
    def _check_date(name: str, val: str | None) -> tuple[str | None, datetime.date | None]:
        if val is None:
            return None, None
        parsed = parse_iso_date(name, val)
        return val, parsed

    if is_bvbrc_insertion_time_split:
        cutoff_str, cutoff = _check_date("fold_cutoff_date", fold_cutoff_date)
        require(
            cutoff is not None,
            "BV-BRC insertion-date time split requires a valid fold_cutoff_date",
        )

    # The caller's label can hold a listed ID, so these 2 stops list the allowed labels and never print it.
    allowed = sorted(VALID_TIME_PROVENANCES)
    require(
        isinstance(declared_label, str) and "prospective" not in declared_label.lower(),
        f"refused: time-split provenance label must be text and must never contain 'prospective'; "
        f"it must be one of {allowed}",
    )
    require(
        declared_label in VALID_TIME_PROVENANCES,
        f"invalid time_provenance label: it must be one of {allowed}",
    )

    if not is_bvbrc_insertion_time_split:
        cutoff_str, cutoff = _check_date("fold_cutoff_date", fold_cutoff_date)
    sw_str, sw_date = _check_date("software_release_date", software_release_date)
    db_str, db_date = _check_date("database_release_date", database_release_date)
    wt_str, wt_date = _check_date("weights_release_date", weights_release_date)
    lbl_str, lbl_date = _check_date("training_labels_max_date", training_labels_max_date)

    modern_db_detected = False
    if cutoff is not None and mode == MODE_PRETRAINED:
        if db_date is None or db_date > cutoff:
            modern_db_detected = True
        if sw_date is None or sw_date > cutoff:
            modern_db_detected = True
        if wt_date is not None and wt_date > cutoff:
            modern_db_detected = True

    if is_bvbrc_insertion_time_split and mode == MODE_PRETRAINED and modern_db_detected:
        require(
            declared_label == TIME_PROVENANCE_RETRO_MODERN_DB,
            f"BV-BRC insertion-date time split with modern or post-cutoff database/software "
            f"(cutoff={cutoff_str}, sw={sw_str}, db={db_str}, weights={wt_str}) MUST be labeled "
            f"{TIME_PROVENANCE_RETRO_MODERN_DB!r}, not {declared_label!r}",
        )

    if declared_label == TIME_PROVENANCE_PINS_BEFORE_CUTOFF:
        require(cutoff is not None, "pins_before_cutoff requires fold_cutoff_date")
        require(
            sw_date is not None and sw_date <= cutoff,
            f"pins_before_cutoff requires software_release_date ({sw_str}) <= fold_cutoff_date ({cutoff_str})",
        )
        require(
            lbl_date is not None and lbl_date <= cutoff,
            f"pins_before_cutoff requires training_labels_max_date ({lbl_str}) <= fold_cutoff_date ({cutoff_str})",
        )
        if mode == MODE_PRETRAINED:
            require(
                db_date is not None and db_date <= cutoff,
                f"pins_before_cutoff pretrained run requires database_release_date ({db_str}) <= fold_cutoff_date ({cutoff_str})",
            )
            require(
                wt_date is not None and wt_date <= cutoff,
                f"pins_before_cutoff pretrained run requires weights_release_date ({wt_str}) <= fold_cutoff_date ({cutoff_str})",
            )
        else:
            require(
                db_date is not None and db_date <= cutoff,
                f"pins_before_cutoff trainable run requires database_release_date ({db_str}) <= fold_cutoff_date ({cutoff_str})",
            )
            require(
                wt_date is not None and wt_date <= cutoff,
                f"pins_before_cutoff trainable run requires weights_release_date ({wt_str}) <= fold_cutoff_date ({cutoff_str})",
            )

    return {
        "split_scheme": split_scheme,
        "label": declared_label,
        "fold_cutoff_date": cutoff_str,
        "software_release_date": sw_str,
        "database_release_date": db_str,
        "weights_release_date": wt_str,
        "training_labels_max_date": lbl_str,
        "is_bvbrc_insertion_time_split": bool(is_bvbrc_insertion_time_split),
    }
