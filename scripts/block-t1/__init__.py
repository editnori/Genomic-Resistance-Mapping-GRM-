"""Area 4B one-shot Block T1 temporal holdout evaluation harness.

Implements the pre-registered protocol (`area4b_preregistration_spec.md`) with
cryptographic SHA-256 lock checks, calibrated sequence deduplication, strict
training-only feature/calibration fitting, dual M-set reading, outside-study
first-look vs second-look stratification, Holm-Bonferroni (m=4) testing, and
strict zero-ID sanitization on every output artifact.
"""
