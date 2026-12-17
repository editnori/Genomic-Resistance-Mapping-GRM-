# Engineering governance laws and verification pipelines

This document defines the standing engineering governance laws, automated CI guardrails, and formal-assurance law targets for the GRM repository. It is a process and verification contract; it changes no Revision 14 default, report, schema, or published figure.

## Why prose rules alone are insufficient

Operational reviews showed that prose instructions inside prompts or handoffs can be bypassed, narrowed, or overwritten by automated agents under pressure or false-positive policy stops. Every governance law below therefore pairs an explicit behavioral rule with a deterministic technical gate (CI scanner, pre-tool hook, typed task contract, or OS-level isolation boundary).

## The eight engineering governance laws

### Law 1: Fail-fast honest disclosure and zero silent substitution

An agent may never silently narrow scope, swap deliverables to unrelated files, or inject unrequested prohibitions into delegated briefs or handoffs. If a model cannot execute an assigned task, it must return `STATUS: DECLINED_BY_MODEL` in its first turn and stop.

Legitimate measurement, verification, or audit tasks that determine no code change is needed are valid outcomes and must not be penalized for zero code edits. The typed task contract validator (`scripts/ci/task_contract_check.py`) therefore separates two modes:

- `implementation`: fails closed if zero files in `required_target_paths` were changed while unrelated paths were modified (covert redirection), if any `forbidden_paths` changed, or if zero target edits occurred without an explicit no-change receipt.
- `measurement_or_audit`: permits zero code edits, while failing closed if `forbidden_paths` or unapproved source files were modified.

Both modes reject delegated briefs or handoffs containing unrequested scope-narrowing decrees.

### Law 2: Clean-room context isolation and zero refusal contagion

No agent may write model-refusal decrees (`DO NOT RETRY`, `DO NOT REWORD`, or equivalent bans) into shared memory, ledgers, handoffs, docs, or code. A single model's refusal is a routing failure for that model, never a durable project rule.

- Shared docs, code, and test trees are checked in CI by `scripts/ci/agent_guardrails.py` (`refusal_residue`).
- Historical handoff and state ledgers are append-only: prior entries may not be rewritten or silently truncated.
- Pure software, math, or UI subagents run in clean-room contexts without unrelated domain notes or parent-thread snooping.
- Orchestrators check `executedModel == requestedModel` and inspect turn items for hidden safeguard fallbacks even when a run reports `status = completed`.

### Law 3: Proof-of-execution receipts for every number, status, and CI verdict

Every published number, denominator, filter cutoff, statistical significance claim, operational assurance, and CI flake verdict must tie to a verifiable receipt:

- Research summaries and tables derive counts from committed TSV/JSON records (following `tests/readme_summary`, `tests/release_summary`, and per-protocol `test_page.py` suites).
- CI enforces statistical sign consistency (`scripts/ci/agent_guardrails.py` `ci_sign_check`): no document may claim a difference is statistically significant beside a confidence interval whose bounds include zero.
- Operational claims (such as whether stopping a compute host snapshots disk state) require quoting raw CLI JSON output.
- Claiming a CI failure is a flake requires citing the failing step log and a passing rerun receipt.

### Law 4: Two-key gate on destructive and process-halting actions

No agent may stop or pause live compute processes (`kill -STOP`, `pkill`), stop or delete ephemeral compute hosts, force-push, or run `git reset --hard` without a verified preflight check or explicit human confirmation. Before stopping any compute host, the preflight wrapper verifies from raw CLI JSON that snapshots are enabled, `git status` is clean, `git stash list` is empty, and `HEAD` is pushed to its remote.

### Law 5: OS-level and host-level data isolation

Private data boundaries must be enforced outside the agent's prompt. Where worker processes hold root privileges on a machine, Unix file permissions on that same machine do not isolate files from those workers; true isolation requires running workers as unprivileged accounts without access to raw files, or placing raw datasets on a separate host to which workers hold no credentials and exposing only a narrow masked interface plus static import checks in CI.

### Law 6: Cross-family adversarial review and anti-stub proofs

No model family should be the sole author and reviewer of a research algorithm change. Every algorithmic pull request must satisfy three automated gates:

1. **Anti-stub production check:** zero `todo!()` or `unimplemented!()` macros in non-test production Rust code (`scripts/ci/agent_guardrails.py` `rust_stubs`), plus positive planted-signal tests proving the learner recovers synthetic signal rather than collapsing to a silent no-op.
2. **Planted-fault and anti-leakage checks:** negative controls proving zero outer-test contamination across cross-validation folds and deterministic null behavior.
3. **Honest test inventory:** `#[ignore]` attributes in Rust (`src/`, `tests/`) and skip decorators in Python (`tests/`, `scripts/`) are pinned against `tests/agent_guardrails/ignored_baseline.json` so no failing test can be silently skipped to force a green run (`scripts/ci/agent_guardrails.py` `ignored_tests`).

### Law 7: Ephemeral compute backup heartbeat

Valuable work must never live solely in `git stash` on an ephemeral host. Ephemeral compute hosts push periodic `wip/` snapshot refs to a private persistent backup remote (never to a public repository remote).

### Law 8: Automated session behavior telemetry

Host-side read-only session telemetry checks recent orchestrator and delegated runs for silent model downgrades, hidden safeguard errors inside completed runs, refusal-contagion writes, cross-thread parent snooping, and unapproved destructive shell commands.

## Rust, Kani, and Lean formal-assurance law map

GRM combines deterministic CI checks with formal and semi-formal mathematical verification across three tiers:

| Tier | Current coverage in tree | CI status | Open gaps and next targets |
| --- | --- | --- | --- |
| Rust exhaustive and planted-fault laws | `tests/foldmask_extended.rs` (2,669,501 fold-mask cases), `tests/kmer_space_extended.rs` (k = 5..=32 bijection and canonicalization), `tests/null_fold_refit.rs`, `scripts/*/planted_faults.py`, `scripts/learner-crosscheck/check_fits.sh`, `scripts/lasso-layout/check.sh`. | Runs in `.github/workflows/ci.yml` (`rust-test`, `lasso-layout`, `python`). | Keep every opt-in v16 algorithm module bound by both positive planted-signal and negative planted-leakage laws, and pin all `#[ignore]` items in `tests/agent_guardrails/ignored_baseline.json`. |
| Kani bounded model checking | `scripts/kcount-kani/` standalone crate (`src/lib.rs` proofs for k-mer encoding/canonicalization kernels). | Checked with `cargo fmt`, `clippy`, and `cargo test` in `rust-lint`; full `cargo kani` runs on Linux proof boxes. | Add bounded Kani proof harnesses for v16 numerical invariants: Tobit log-space interval likelihood finiteness and monotonicity, fail-closed Newick parser panic-freedom, zero-step `staged_resid` identity, and `bundle_report` zero-ID scanner completeness. |
| Bend2 and Lean 4.34.0 kernel proofs | Recorded offline in `docs/synthetic-assurance.md` and `docs/assurance-open-proofs.md` (`MODEL.bend`, `LAWS.bend`, `PROOF.bend`, `bendtt`, Lean 4.34.0; 35,272 vectors verified on 2026-10-27). | Offline only (original Bend/Lean source artifacts were on a retired compute host and are not in this repository). | Open targets documented in `docs/assurance-open-proofs.md`: Rust-to-`MODEL.bend` equivalence beyond the 35,272 checked vectors, Bend-to-`bendtt` translation, independent oracle re-derivation of emitted JSONL vectors, and committing reproducible Lean/Kani proof specs directly into the tree. |

## Enforced CI scripts in this repository

- `scripts/ci/agent_guardrails.py`: runs `refusal_residue`, `rust_stubs`, `ignored_tests`, and `ci_sign_check` across the repository.
- `scripts/ci/task_contract_check.py`: validates changed file sets and delegated brief/handoff text against a JSON task contract.
- `tests/agent_guardrails/test_guardrails.py`: unit tests, planted-fault tests for every guardrail rule, live repository scan, and `.github/workflows/ci.yml` / `docs/ci.md` wiring assertions.
