"""Standalone Wave 7C/8B/8C regulatory schema validation and 4-gate SNP-GRM sieve.

Zero-ID-safe utility module: operates strictly on numeric matrices, aggregate
schema records, and integer group indices (never emits genome or sample IDs).
"""

from .reg7c_strict import (
    CONSENSUS_MINORITY_MAX,
    CORE_PRESENCE_MIN,
    FoldSafeConsensusOrientator,
    PorinCall,
    Reg7cFeatureRecord,
    Reg7cSchemaReport,
    codon_register_guard,
    porin_loop_fs_guard,
    validate_reg7c_schema,
)
from .snp_grm_sieve import (
    SIEVE_SCHEMA,
    FourGateConfig,
    FourGateResult,
    LmmNullFit,
    bh_fdr,
    build_low_rank_snp_grm,
    fit_lmm_reml,
    genomic_inflation_lambda,
    lmm_scan,
    run_four_gate_sieve,
)

__all__ = [
    "CONSENSUS_MINORITY_MAX",
    "CORE_PRESENCE_MIN",
    "FoldSafeConsensusOrientator",
    "FourGateConfig",
    "FourGateResult",
    "LmmNullFit",
    "PorinCall",
    "Reg7cFeatureRecord",
    "Reg7cSchemaReport",
    "SIEVE_SCHEMA",
    "bh_fdr",
    "build_low_rank_snp_grm",
    "codon_register_guard",
    "fit_lmm_reml",
    "genomic_inflation_lambda",
    "lmm_scan",
    "porin_loop_fs_guard",
    "run_four_gate_sieve",
    "validate_reg7c_schema",
]
