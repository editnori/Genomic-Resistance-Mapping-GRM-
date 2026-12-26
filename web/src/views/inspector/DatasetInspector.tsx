// The dataset inspector: one near-full-canvas overlay with a fixed header
// and one vertical scroll owner. The header carries the title, one status
// row (the audit in plain words and the dataset's facts), and the section
// pills, which follow the scroll. The body opens on the learner comparison
// (how well resistance is predicted here, and by which learner), then the
// model and the rest of the evidence in order. Header and body share one
// column. The panel grows from the row that launched it.

import { useEffect, useLayoutEffect, useRef, useState, type RefObject } from "react";
import type { CatalogRow, DatasetReport, EvalConfig, EvaluationAudit, Manifest, Research } from "../../data/schema";
import { datasetTitle, distance, int, mgL, pct, plural, speciesName } from "../../data/format";
import { loadErrorText, useBaselines, useDataset, useIntervals, useReportDigest, useResearch, type Resource } from "../../data/load";
import { intervalsFor, type Intervals } from "../../data/intervals";
import { baselinesFor, type Baselines } from "../../data/baselines";
import { splitAbsence, splitOf } from "../../data/derive/dataset";
import { auditOf } from "../../data/derive/evaluation";
import { minClassOf } from "../../data/derive/overview";
import type { Navigator } from "../../app/router";
import { ModalDialog } from "../../ui/ModalDialog";
import { Disclosure, FactRows, FOCUS_RING, GhostButton, PanelState } from "../../ui/primitives";
import { takeLaunch } from "../../ui/launch";
import { ClassName } from "../../ui/drugClass";
import { AUDIT_READING, AUDIT_SCOPE } from "../../ui/EvaluationNotice";
import { LearnerSection } from "./LearnerSection";
import { ModelSection } from "./ModelSection";
import { MechanismSection } from "./MechanismSection";
import { MicSection } from "./MicSection";
import { LineageSection } from "./LineageSection";
import { ClindamycinNote } from "./ClindamycinNote";

/** The section pills, in body order; each names its section's heading. */
const JUMPS = [
  { id: "ds-learners", label: "Learners" },
  { id: "ds-model", label: "Interpretable model" },
  { id: "ds-mechanisms", label: "Genes and panels" },
  { id: "ds-designer", label: "Marker designer" },
  { id: "ds-mic", label: "MIC" },
  { id: "ds-lineages", label: "Lineages" },
] as const;

/** The pill of the section the reader is in: the last whose top has passed
 *  the scroll owner's top edge, or the last section at the very bottom. */
const useCurrentSection = (scroller: RefObject<HTMLDivElement | null>, ready: boolean): string => {
  const [current, setCurrent] = useState<string>(JUMPS[0].id);
  useEffect(() => {
    const el = scroller.current;
    if (el === null || !ready) return undefined;
    const read = () => {
      const edge = el.getBoundingClientRect().top + 24;
      const present = JUMPS.filter((j) => document.getElementById(j.id) !== null);
      let at: string = present[0]?.id ?? JUMPS[0].id;
      for (const j of present) {
        if (document.getElementById(j.id)!.getBoundingClientRect().top <= edge) at = j.id;
      }
      if (el.scrollTop > 0 && el.scrollTop + el.clientHeight >= el.scrollHeight - 2) at = present[present.length - 1]?.id ?? at;
      setCurrent(at);
    };
    // Scroll events already arrive at most once per frame.
    read();
    el.addEventListener("scroll", read, { passive: true });
    return () => el.removeEventListener("scroll", read);
  }, [scroller, ready]);
  return current;
};

/** The dataset's audit in the header, in plain words: its scope when it
 *  passes, a bold state when it does not; the body lists the reasons. */
const AuditWords = ({ audit }: { audit: EvaluationAudit }) =>
  audit.valid ? (
    <span>{AUDIT_SCOPE}</span>
  ) : (
    <strong className="font-semibold text-coral-text">{audit.revision === 0 ? "Unaudited, provisional" : "Provisional metrics"}</strong>
  );

/** Why this dataset's metrics are provisional, as text above the evidence.
 *  Nothing when the evaluation passes. */
const ProvisionalNote = ({ audit }: { audit: EvaluationAudit }) =>
  audit.valid ? null : (
    <div role="note" className="border-y border-hair py-3">
      <p className="prose-measure text-body text-ink">
        <strong className="font-semibold">{audit.revision === 0 ? "Unaudited, provisional." : "Provisional metrics."}</strong>{" "}
        {audit.revision === 0
          ? "This report predates the evaluation audit, so its metrics are unaudited."
          : `This dataset's evaluation (audit revision ${audit.revision}) does not pass the current evaluation audit.`}{" "}
        {AUDIT_READING}
      </p>
      {audit.reasons.length === 0 ? null : (
        <ul className="type-note mt-1.5 list-disc space-y-0.5 pl-5">
          {audit.reasons.map((r) => (
            <li key={r}>{r}</li>
          ))}
        </ul>
      )}
    </div>
  );

const known = (...values: unknown[]): boolean => values.every((v) => typeof v === "number" && Number.isFinite(v));

/** The learner settings a report records, one line each, skipping any the
 *  report leaves out; the fitted rules, trees, and weights are in the
 *  sections above. */
export const settingRows = (c: EvalConfig): { label: string; value: string }[] => [
  ...(known(c.folds, c.inner_folds) ? [{ label: "Cross-validation", value: `${int(c.folds)} outer folds; ${int(c.inner_folds)} inner folds for tuning` }] : []),
  ...(known(c.scm_max_rules) ? [{ label: "Set covering machine", value: `Up to ${plural(c.scm_max_rules, "rule")}` }] : []),
  ...(known(c.cart_max_depth) ? [{ label: "Decision tree", value: `Depth up to ${int(c.cart_max_depth)}, chosen by inner cross-validation` }] : []),
  ...(known(c.forest?.n_trees, c.forest?.subsample, c.forest?.max_depth, c.forest?.min_leaf)
    ? [
        {
          label: "Random forest",
          value: `${plural(c.forest.n_trees, "tree")}, each on ${pct(c.forest.subsample, 0)} of the isolates, depth up to ${int(c.forest.max_depth)}, at least ${int(c.forest.min_leaf)} per leaf`,
        },
      ]
    : []),
  ...(known(c.gbt?.rounds, c.gbt?.learning_rate, c.gbt?.max_depth, c.gbt?.colsample, c.gbt?.patience)
    ? [
        {
          label: "Gradient boosting",
          value: `Up to ${plural(c.gbt.rounds, "round")} at learning rate ${c.gbt.learning_rate}, depth up to ${int(c.gbt.max_depth)}, each tree on ${pct(c.gbt.colsample, 0)} of the features, stopping after ${plural(c.gbt.patience, "round")} without gain`,
        },
      ]
    : []),
  ...(known(c.lasso_lambdas, c.screened_features) ? [{ label: "Lasso", value: `${plural(c.lasso_lambdas, "penalty", "penalties")} tried on ${plural(c.screened_features, "screened feature")}` }] : []),
  ...(known(c.seed) ? [{ label: "Seed", value: String(c.seed) }] : []),
];

/** The header's MIC-label count: the labels left out when the report counts
 *  them, the samples labeled from MIC in a report from before the audit. */
const micLabelWords = (row: CatalogRow): string =>
  row.labels_from_mic_excluded != null
    ? ` · ${plural(row.labels_from_mic_excluded, "MIC-inferred label")} left out`
    : row.labels_from_mic != null && row.labels_from_mic > 0
      ? ` · ${int(row.labels_from_mic)} labels inferred from MIC`
      : "";

const MethodFold = ({ r, current }: { r: DatasetReport; current?: number }) => {
  const audit = auditOf(r, current);
  const c = r.counts;
  const random = splitOf(r, "random");
  const lineage = splitOf(r, "lineage");
  // Reports from before the evaluation audit trained on MIC-inferred labels.
  const legacy = c.labels_from_mic !== undefined && c.labels_from_mic > 0;
  const recorded = (v?: number) => v === undefined ? "Not recorded" : int(v);
  const excluded = c.labels_from_mic_excluded;
  // Counted genomes with an R or S label for the drug: samples plus left out.
  const labeled = c.samples + (excluded ?? 0);
  const minimum = minClassOf(c.min_class);
  return (
    <Disclosure>
      <FactRows
        rows={[
          { label: "Evaluation audit", value: audit.valid ? `Passes, revision ${audit.revision}` : `Provisional. ${audit.reasons.join(" ")}` },
          { label: "Isolates", value: `${int(c.samples)}: ${int(c.resistant)} resistant, ${int(c.susceptible)} susceptible` },
          {
            label: "Class minimum",
            value: `${int(minimum)} resistant and ${int(minimum)} susceptible isolates${legacy ? "" : " with a reported call"}`,
          },
          legacy && c.labels_from_mic !== undefined
            ? { label: "Samples labeled from MIC", value: `${int(c.labels_from_mic)} of ${int(c.samples)} (${pct(c.samples > 0 ? c.labels_from_mic / c.samples : null)})` }
            : {
                label: "MIC-inferred labels left out",
                value:
                  excluded === undefined
                    ? "Not recorded in this report"
                    : `${int(excluded)} of the ${int(labeled)} counted genomes with a resistant or susceptible label (${pct(labeled > 0 ? excluded / labeled : null)})`,
              },
          {
            label: "Cohort breakpoint",
            value:
              r.breakpoint === undefined ? "Not recorded" : r.breakpoint === null
                ? "No inferred breakpoint; calls as reported"
                : `Resistant above ${mgL(r.breakpoint.r_above)} mg/L, agreeing with ${pct(r.breakpoint.agreement)} of ${int(r.breakpoint.n)} reported calls; ${legacy ? "used to infer labels for isolates with an MIC but no call" : "it labels genomes with an MIC but no reported call, and this evaluation leaves those labels out"}`,
          },
          { label: "Features", value: c.features === undefined || c.min_support === undefined ? recorded(c.features) : `${int(c.features)} presence patterns carried by at least ${int(c.min_support)} isolates` },
          { label: "Patterns", value: recorded(c.patterns) },
          { label: "K-mers", value: `${recorded(c.kmers)} (${c.k === undefined ? "k not recorded" : `k = ${c.k}`})` },
          { label: "Lineages", value: c.lineages === undefined || !known(r.lineage_threshold) ? recorded(c.lineages) : `${int(c.lineages)} at Mash distance ${distance(r.lineage_threshold)}` },
          { label: "Random split", value: random === undefined ? `Not available: ${splitAbsence(r, "random")}` : `${random.folds} stratified folds` },
          { label: "Lineage split", value: lineage === undefined ? `Not available: ${splitAbsence(r, "lineage")}` : `${lineage.folds} folds over ${int(lineage.n_groups)} lineages` },
          ...(r.eval_config === undefined ? [{ label: "Learner settings", value: "Not saved with this report" }] : settingRows(r.eval_config)),
          { label: "Run time", value: known(r.seconds) ? `${Math.round(r.seconds / 60)} minutes` : "Not recorded" },
        ]}
      />
      <p className="type-note">
        {legacy
          ? "Labels inferred from MIC are isolates with a measured MIC but no reported call, called against the cohort breakpoint above."
          : "Every isolate here has a reported resistant or susceptible lab call. Genomes whose label was inferred from MIC at the cohort breakpoint are left out; no learner or MIC regression trains or is scored on them."}
      </p>
    </Disclosure>
  );
};

/** The inspector's one column, shared by the header and the body. */
const COLUMN = "mx-auto w-full max-w-[1200px] px-4 sm:px-8";

const Body = ({
  r,
  row,
  manifest,
  current,
  research,
  intervals,
  baselines,
  digest,
}: {
  r: DatasetReport;
  row?: CatalogRow;
  manifest: Manifest;
  current: number | undefined;
  research: Resource<Research>;
  intervals: Resource<Intervals>;
  /** The baselines file as pinned to this report, or null. */
  baselines: Baselines | null;
  /** The SHA-256 of the report's bytes as this page read them: undefined
   *  until they are hashed, null when they could not be. The clindamycin
   *  note shows only for the bytes its check read. */
  digest: string | null | undefined;
}) => {
  const peerClass = row?.drug_class ?? null;
  const classPeers =
    peerClass === null
      ? []
      : manifest.datasets.filter((d) => d.drug_class === peerClass && d.best_lineage !== null).map((d) => d.best_lineage!);
  return (
  <div className={`${COLUMN} space-y-8 pb-16 pt-6`}>
    <ProvisionalNote audit={auditOf(r, current)} />
    <div className="space-y-10">
      <LearnerSection
        r={r}
        research={research}
        intervals={intervalsFor(intervals.status === "ready" ? intervals.data : null, r)}
        baselines={baselines}
        peerContext={peerClass === null || classPeers.length < 3 ? undefined : { poolName: `${peerClass} datasets`, peers: classPeers }}
      />
      <ClindamycinNote r={r} digest={digest} />
      <ModelSection r={r} row={row} />
      <MechanismSection r={r} />
      <MicSection r={r} research={research} baselines={baselines} />
      <LineageSection r={r} />
      <MethodFold r={r} current={current} />
    </div>
  </div>
  );
};

export const DatasetInspector = ({ id, manifest, nav }: { id: string; manifest: Manifest; nav: Navigator }) => {
  const report = useDataset(id);
  const panel = useRef<HTMLDivElement | null>(null);
  const scroller = useRef<HTMLDivElement | null>(null);
  const section = useCurrentSection(scroller, report.status === "ready");
  // Grow from the launching row's centre, read once as the panel opens.
  useLayoutEffect(() => {
    const at = takeLaunch();
    const el = panel.current;
    if (at === null || el === null) return;
    const box = el.getBoundingClientRect();
    el.style.setProperty("--launch-x", `${Math.round(at.x - box.left)}px`);
    el.style.setProperty("--launch-y", `${Math.round(at.y - box.top)}px`);
  }, []);
  // Fetched beside the report; a missing or invalid file reads as no research.
  const research = useResearch();
  const intervals = useIntervals(id);
  // Optional too, and shown only when pinned to the report's bytes as read.
  const baselineFile = useBaselines(id);
  const digest = useReportDigest(id);
  const row = manifest.datasets.find((d) => d.id === id);
  const title = row === undefined ? id : datasetTitle(row);
  // The report's own audit once loaded; the manifest row's copy before.
  const audit = report.status === "ready" ? auditOf(report.data, manifest.evaluation_revision) : row === undefined ? null : auditOf(row, manifest.evaluation_revision);
  return (
    <ModalDialog labelledBy="inspector-title" onClose={nav.closeDataset}>
      <div className="absolute inset-0 bg-paper/60 backdrop-blur-[2px]" aria-hidden="true" onClick={nav.closeDataset} />
      <div
        ref={panel}
        className="inspector-in absolute inset-0 flex flex-col overflow-hidden border border-hair bg-paper-pure text-ink shadow-[var(--surface-shadow)] sm:inset-3 sm:rounded-xl lg:inset-x-6 lg:inset-y-4"
      >
        <header className="shrink-0 border-b border-hair pb-2.5 pt-3">
          <div className={`${COLUMN} flex flex-wrap items-start justify-between gap-x-6 gap-y-2`}>
          {/* The title block shrinks and its status line wraps, so the
              buttons keep the title's line wherever both fit. */}
          <div className="min-w-0 flex-1 basis-80">
            <h2 id="inspector-title" className="text-headline font-semibold tracking-tight text-ink">
              {title}
            </h2>
            {row !== undefined ? (
              <p className="mt-0.5 flex flex-wrap items-center gap-x-2 gap-y-1 text-note text-muted-text">
                <i>{row.species}</i>
                <span aria-hidden="true">·</span>
                {audit !== null ? (
                  <>
                    <AuditWords audit={audit} />
                    <span aria-hidden="true">·</span>
                  </>
                ) : null}
                <span>
                  <ClassName drugClass={row.drug_class} /> · {int(row.n)} isolates, {int(row.n_resistant)} resistant · {row.lineages == null ? "Lineage count unavailable" : plural(row.lineages, "lineage")}
                  {micLabelWords(row)}
                </span>
              </p>
            ) : null}
          </div>
          <div className="flex items-center gap-2">
            {row !== undefined ? (
              <GhostButton onClick={() => nav.go({ view: "species", species: row.species_slug })}>
                {speciesName(row.species)} lineages
              </GhostButton>
            ) : null}
            <GhostButton onClick={nav.closeDataset}>Close</GhostButton>
          </div>
          </div>
          {report.status === "ready" ? (
            // The current section's underline sits on the header's rule.
            <nav aria-label="Sections" className={`${COLUMN} -mb-[11px] mt-1.5`}>
              <div className="scroll-thin -mx-1 flex gap-4 overflow-x-auto px-1 pt-0.5">
                {JUMPS.map((j) => (
                  <button
                    key={j.id}
                    type="button"
                    aria-current={section === j.id ? "true" : undefined}
                    onClick={() =>
                      document.getElementById(j.id)?.scrollIntoView({ behavior: window.matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth", block: "start" })
                    }
                    className={`ui-control-target inline-flex h-8 shrink-0 items-center whitespace-nowrap rounded-sm border-b-2 text-control transition-[color,border-color] duration-fast ease-out ${FOCUS_RING} ${
                      section === j.id ? "border-ink font-semibold text-ink" : "border-transparent font-medium text-muted-text hover:border-hair hover:text-blue"
                    }`}
                  >
                    {j.label}
                  </button>
                ))}
              </div>
            </nav>
          ) : null}
        </header>
        {/* The dialog opens with focus on its body, so arrow keys scroll it
            and no header control opens its tip on arrival. */}
        <div
          ref={(el) => {
            scroller.current = el;
            el?.setAttribute("autofocus", "");
          }}
          tabIndex={-1}
          data-modal-scroll-owner="true"
          className="min-h-0 flex-1 overflow-y-auto overscroll-contain focus:outline-none"
        >
          {report.status === "ready" ? (
            <Body
              r={report.data}
              row={row}
              manifest={manifest}
              current={manifest.evaluation_revision}
              research={research}
              intervals={intervals}
              baselines={baselinesFor(baselineFile.status === "ready" ? baselineFile.data : null, report.data, digest)}
              digest={digest}
            />
          ) : (
            <div className={`${COLUMN} py-8`}>
              {report.status === "loading" ? (
                <PanelState kind="loading" title="Loading the dataset report" />
              ) : (
                <PanelState kind="error" title="This dataset report could not be read" message={loadErrorText(report.error)} />
              )}
            </div>
          )}
        </div>
      </div>
    </ModalDialog>
  );
};
