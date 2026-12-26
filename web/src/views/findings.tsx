// The report's findings, shared by Overview and Present: the data behind the
// reports, what holding out whole lineages costs, the five learners side by
// side, the two error rates against the test-device bars, GRM's known-gene
// rules, the lead PCR panel, MIC prediction, and the reports' models on newly
// deposited genomes. Each is a plain title, a
// lead with its count and denominator, a figure that shows that number, and
// a caption that says what a mark is; the page adds short notes on coverage,
// visible inline. Every number comes from data/derive at render time.

import { useEffect, useId, useLayoutEffect, useRef, useState, type MouseEvent, type ReactNode } from "react";
import type { CatalogRow, Manifest } from "../data/schema";
import { LEARNER_NAME, datasetTitle, dateText, int, learnerInSentence, limitPct, listWords, pct, plural, points, speciesName } from "../data/format";
import { BARS, BARS_SCOPE, barWords } from "../data/metrics";
import {
  CATALOG_CUTOFF,
  UNIFORM_SHARE,
  catalogSummary,
  classMinimum,
  classRows,
  micSummary,
  noBestWords,
  speciesCount,
  splitSummary,
  type CatalogSummary,
  type ClassMinimum,
  type MicSummary,
  type SplitSummary,
} from "../data/derive/overview";
import {
  FITTED,
  GUIDANCE_WORDING,
  ZERO_MISS_FLOOR,
  atZeroMissFloor,
  barSummary,
  learnerSummary,
  ruleBands,
  wordingSummary,
  type BarSummary,
  type LearnerRow,
  type LearnerSummary,
  type RuleBand,
  type WordingSummary,
  type Who,
} from "../data/derive/evidence";
import { coverageWords, noCallWords, leadPanel, panelsWithoutBest, pool, share, type PanelRowJoined } from "../data/derive/tests";
import { BEST_LEARNER_WORDS, splitReasonShort } from "../data/derive/dataset";
import { manifestAudit } from "../data/derive/evaluation";
import { routeHref, type Navigator } from "../app/router";
import { catalogWords } from "../app/ReportStatus";
import { AxisX, LABEL_CLASS, labelWidth, linear, MarkListbox, PlacedText, placeLabels, RefLine, ticks, useWidth, type ListMark } from "../charts/kit";
import { GapSwarm, MicStrip } from "../charts/DotStrip";
import { CatalogScatter } from "../charts/CatalogScatter";
import { InputRows, type InputGroup } from "../charts/InputRows";
import { OutsideScatter, type OutsidePanel } from "../charts/OutsideScatter";
import {
  INPUT_COMPARISON,
  INPUT_LEARNERS,
  armById,
  inputSummary,
  namedRow,
  prediction,
  signPRange,
  speciesIndex,
  untunedLearners,
  type InputArm,
  type InputLearner,
  type LearnerCounts,
} from "../data/derive/inputs";
import { ONE_STUDY_ALL, OUTSIDE_LEARNERS, OUTSIDE_STUDY, outsidePoints, populationById, populationSummary, type Learner as OutsideLearner, type PopulationSummary } from "../data/derive/outside";
import { STUDY_LEARNERS, STUDY_SPLIT, studySplitSummary, type StudyContrast } from "../data/derive/studySplit";
import { OTHER_DATABASE, OTHER_DB_LEARNERS, otherDatabaseSummary } from "../data/derive/otherDatabase";
import { ADDITIONAL_STUDIES, COMPARISON_LEARNERS } from "../data/derive/additionalStudies";
import { FOCUS_RING, ScrollFrame, type Fit } from "../ui/primitives";
import { classDropRows, MicPlateStrip, SplitDumbbell, WholePartsBar } from "../charts/amr";
import { micBaselineSummary, type MicBaselineSummary, type MicConstant } from "../data/baselines";
import { AUDIT_READING, AUDIT_SCOPE } from "../ui/EvaluationNotice";
import { PanelEvidence } from "./PanelEvidence";

export type FindingId =
  | "corpus"
  | "lineage"
  | "learners"
  | "bars"
  | "catalog"
  | "panels"
  | "mic"
  | "outside"
  | "study-split"
  | "other-database"
  | "comparisons"
  | "inputs";

/** What a deck gives a figure that may continue onto further slides: the
 *  measured box, the page to draw and the page count, and, while the deck
 *  measures, where to report how many pages the figure needs at that size.
 *  A page passes none of these and gets every row. */
export interface PagedFit extends Fit {
  page?: number;
  pages?: number;
  onPages?(pages: number): void;
}

export type FindingFigure = ReactNode | ((fit: PagedFit) => ReactNode);

export interface FindingMore {
  label: string;
  body: ReactNode;
}

export interface Finding {
  id: FindingId;
  /** A plain section name. */
  title: string;
  /** The answer with its count and denominator: the page's lead, or a
   *  slide's one-sentence headline. */
  result: string;
  figure: FindingFigure;
  caption: string;
  /** Page only: short notes on coverage under the caption. */
  note?: ReactNode;
  /** Page only: longer notes folded behind an explicit disclosure so the main
   *  scroll stays clean while keeping every caveat and detail one click away. */
  notesFold?: FindingMore;
  /** Page only: a centered plot-and-legend unit, or a strip across the
   *  full width. */
  span: "unit" | "wide";
  /** Page only: the evidence behind the figure, each part under one explicit
   *  control of its own. */
  more?: FindingMore | readonly FindingMore[];
  /** Deck only: the figure continues onto further slides when its rows do
   *  not fit at their minimum height. */
  continues?: boolean;
}

export interface FindingOptions {
  /** Overview builds the page's lead and notes; Present a slide's headline. */
  page: boolean;
  /** Page only: marks and names open their reports, and the corpus counts
   *  link to their sources. Present passes none, so the deck stays static. */
  nav?: Navigator;
  /** Each MIC dataset's constant from its baselines file (micConstants);
   *  absent while the files load or when none was published. */
  micConstants?: ReadonlyMap<string, MicConstant>;
}

// ---- links and the status line -------------------------------------------------

/** A link's look: blue words, underlined, the focus ring on keyboard focus.
 *  The weight is the caller's. */
export const LINK = `rounded-sm text-blue underline decoration-blue/40 underline-offset-2 transition-colors duration-fast ease-out hover:decoration-blue ${FOCUS_RING}`;

/** A plain click on an in-app link navigates in place; a modified or middle
 *  click keeps the browser's own behavior, such as a new tab. */
export const inApp =
  (go: () => void) =>
  (e: MouseEvent<HTMLAnchorElement>): void => {
    if (e.defaultPrevented || e.button !== 0 || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey) return;
    e.preventDefault();
    go();
  };

/** Data view at one of its sections; DataView scrolls to the hash and moves
 *  focus to the section's heading. */
export const dataHref = (anchor: string): string => `${routeHref({ view: "data", species: null, dataset: null })}#${anchor}`;

export const openDataAt = (nav: Navigator, anchor: string): void => {
  const next = { view: "data" as const, species: null, hash: anchor };
  nav.go(next);
  if (window.location.hash !== `#${anchor}`) window.history.replaceState(window.history.state, "", dataHref(anchor));
};

/** Methods view at one of its sections; MethodsView scrolls to the hash
 *  and moves focus to the section's heading. */
export const methodsHref = (anchor: string): string => `${routeHref({ view: "methods", species: null, dataset: null })}#${anchor}`;

export const openMethodsAt = (nav: Navigator, anchor: string): void => {
  // A router that takes a hash pushes it with the path, keeping this entry's
  // place for Back; one that does not gets it written onto the new entry.
  const next = { view: "methods" as const, species: null, hash: anchor };
  nav.go(next);
  if (window.location.hash !== `#${anchor}`) window.history.replaceState(window.history.state, "", methodsHref(anchor));
};

/** Scrolls a section of the current view into place and moves focus to its
 *  heading, so the keyboard continues from there. */
export const showSection = (id: string, smooth = false): void => {
  const target = document.getElementById(id);
  if (target === null) return;
  const reduced = typeof window.matchMedia === "function" && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  target.scrollIntoView?.({ block: "start", behavior: smooth && !reduced ? "smooth" : "auto" });
  target.querySelector<HTMLElement>("h2[tabindex], h3[tabindex]")?.focus({ preventScroll: true });
};

/** A report section's heading: its number, then its plain name. A link that
 *  jumps to the section moves focus here; it is never a tab stop. */
export const SectionHeading = ({ id, n, children }: { id: string; n: number; children: ReactNode }) => (
  <h2 id={`${id}-title`} tabIndex={-1} className={`flex items-baseline gap-3 rounded-sm text-headline font-semibold tracking-tight text-ink ${FOCUS_RING}`}>
    <span className="tabular-nums text-muted-text">{n}</span> <span>{children}</span>
  </h2>
);

const Sep = () => <span aria-hidden="true">·</span>;

/** The status line's link to where the scope is spelled out: the line's own
 *  muted words, underlined. */
export const STATUS_LINK = `rounded-sm underline decoration-current/40 underline-offset-2 transition-colors duration-fast ease-out hover:text-blue hover:decoration-current ${FOCUS_RING}`;

/** The report's one status line, in plain words: when it was built, the
 *  catalog version, and the scope every number shares. A provisional audit
 *  names itself in bold instead; AuditReasons lists why. */
export const ReportLine = ({ manifest, scope }: { manifest: Manifest; scope?: ReactNode }) => {
  const audit = manifestAudit(manifest);
  return (
    <>
      <span>Report built {dateText(manifest.generated_at)}</span> <Sep /> <span>{catalogWords(manifest)}</span>
      {audit.total === 0 ? null : (
        <>
          {" "}
          <Sep /> {audit.invalid > 0 ? <strong className="font-semibold text-coral-text">Provisional metrics</strong> : (scope ?? <span>{AUDIT_SCOPE}</span>)}
        </>
      )}
    </>
  );
};

/** Why the metrics are provisional, under the status line: the count and
 *  each distinct reason, as text. Nothing when every evaluation passes. */
export const AuditReasons = ({ manifest }: { manifest: Manifest }) => {
  const audit = manifestAudit(manifest);
  if (audit.total === 0 || audit.invalid === 0) return null;
  return (
    <div role="note" className="mt-4 max-w-3xl text-note text-ink">
      <p>
        <strong className="font-semibold">Provisional metrics.</strong>{" "}
        {audit.invalid === audit.total
          ? "No dataset evaluation in this report passes the evaluation audit."
          : `${int(audit.invalid)} of ${int(audit.total)} dataset evaluations do not pass the evaluation audit; the rest pass it.`}{" "}
        {AUDIT_READING}
      </p>
      <ul className="mt-1.5 list-disc space-y-0.5 pl-5 text-muted-text">
        {audit.reasons.map((r) => (
          <li key={r}>{r}</li>
        ))}
      </ul>
    </div>
  );
};

// ---- the report's words ------------------------------------------------------------

const sum = (values: readonly number[]): number => values.reduce((a, b) => a + b, 0);

const WORDS = ["No", "One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten"];

/** A count that opens a sentence, spelled out up to ten: "Six datasets". */
export const spelled = (n: number, one: string, many = `${one}s`): string => `${WORDS[n] ?? int(n)} ${n === 1 ? one : many}`;

/** A count inside a sentence, spelled out up to ten: "four because". */
const spelledLower = (n: number): string => (WORDS[n] ?? int(n)).toLowerCase();

/** "237 datasets have a report. They cover 13 species and use 21,889
 *  genomes, chosen from 119,072 genomes that passed quality control (QC)." */
export const cohortLead = (m: Manifest): string => {
  const reports = m.datasets.length;
  const one = reports === 1;
  return `${plural(reports, "dataset")} ${one ? "has" : "have"} a report. ${one ? "It covers" : "They cover"} ${plural(speciesCount(m), "species", "species")} and ${one ? "uses" : "use"} ${int(sum(m.species.map((s) => s.genomes_analyzed)))} genomes, chosen from ${int(m.funnel.genomes_passing_qc)} genomes that passed quality control (QC).`;
};

/** What a report needs, in one sentence: the class minimum every report
 *  records, or each minimum with its report count when they differ. */
export const minimumSentence = (c: ClassMinimum): string => {
  const genomes = "selected genomes with a reported call and no conflicting call";
  if (c.kind === "value") return `A report needs ${int(c.value)} resistant and ${int(c.value)} susceptible ${genomes}.`;
  if (c.kind === "unknown") return `A report needs enough resistant and susceptible ${genomes}. The class minimum is unavailable for some reports.`;
  if (c.kind === "unavailable") return `A report needs enough resistant and susceptible ${genomes}; no report records the minimum yet.`;
  return `A report needs enough resistant and susceptible ${genomes}: ${listWords(c.reports.map(([minimum, n]) => `at least ${int(minimum)} of each in ${plural(n, "report")}`))}.`;
};

/** The most genomes any species contributes, and whether that reads as a
 *  cap: some species sits exactly there with more labeled genomes than it
 *  used. */
export const selectionCap = (m: Manifest): { cap: number; capped: boolean } => {
  const analyzed = m.species.filter((s) => s.genomes_analyzed > 0);
  const cap = Math.max(0, ...analyzed.map((s) => s.genomes_analyzed));
  return { cap, capped: analyzed.some((s) => s.genomes_analyzed === cap && s.genomes_labeled > cap) };
};

/** What this run covers and why a curated dataset may have no report, in
 *  the four sentences a reader needs before reading any count. */
export const coverageNote = (m: Manifest): string => {
  const analyzed = m.species.filter((s) => s.genomes_analyzed > 0);
  const waiting = m.species.filter((s) => s.genomes_analyzed === 0 && s.datasets_curated > 0);
  const unreported = sum(analyzed.map((s) => Math.max(0, s.datasets_curated - s.datasets_reported)));
  const { cap, capped } = selectionCap(m);
  const selection = capped
    ? `In this run, selection is capped at ${int(cap)} genomes per species when more are eligible. Some datasets have fewer because genomes failed QC or had no FASTA file, the file that holds the DNA sequence.`
    : "In this run, every labeled genome that passed QC and has a FASTA file, the file that holds the DNA sequence, is selected.";
  const missing =
    unreported === 0
      ? "Every dataset in these species that passed curation has a report."
      : `${spelled(unreported, "dataset")} in these species passed curation but ${unreported === 1 ? "has" : "have"} no report.`;
  const outside =
    waiting.length === 0
      ? ""
      : ` Another ${plural(waiting.length, "species", "species")} (${plural(sum(waiting.map((s) => s.datasets_curated)), "dataset")} that passed curation) ${waiting.length === 1 ? "was" : "were"} not analyzed. ${waiting.length === 1 ? "Its" : "Their"} FASTA files are stored apart from the data this run read.`;
  return `${selection} ${minimumSentence(classMinimum(m.datasets))} ${missing}${outside}`;
};

/** The lineage lead: both medians, the datasets past 5 points, and the
 *  median loss, over the paired datasets. */
export const lineageLead = (s: SplitSummary): string => {
  if (s.nLineage === 0 || s.medianGap === null || s.medianRandom === null || s.medianLineage === null) return "No dataset has a lineage-held-out result yet.";
  const verb = s.medianLineage <= s.medianRandom ? "lowers" : "raises";
  const lose = s.nLargeGap === 1 ? "loses" : "lose";
  const median = s.medianGap >= 0 ? `the median loss is ${points(s.medianGap)}` : `the median dataset gains ${points(-s.medianGap)}`;
  return `A learner can score well by recognising a genome's close relatives, so each dataset is also tested on whole lineages it never saw. Holding them out ${verb} median balanced accuracy from ${pct(s.medianRandom)} on a random split to ${pct(s.medianLineage)}. The random-split figure is each dataset's best of five learners, picked on the same folds that score it, so it runs a little above what one learner named in advance would score. ${int(s.nLargeGap)} of ${plural(s.nLineage, "dataset")} ${lose} more than 5 points; ${median}.`;
};

/** The catalog lead: what the rule is, then within the cutoff or ahead,
 *  split into ahead and within, then the rest, which trail by more than the
 *  cutoff. */
export const catalogLead = (c: CatalogSummary): string => {
  if (c.nCompared === 0) return "No dataset has both a known-gene rule and a lineage-held-out result yet.";
  const cut = Math.round(CATALOG_CUTOFF * 100);
  const { ahead, within, behind } = c.regions;
  return `A known-gene rule needs no training: it calls a genome resistant when it carries a known resistance gene for the drug. Against the best learner with lineages held out, these rules are within ${cut} points or ahead on ${int(c.within.get(CATALOG_CUTOFF) ?? 0)} of ${plural(c.nCompared, "dataset")}: ${int(ahead)} ahead by more than ${cut} and ${int(within)} within ${cut}. They trail by more than ${cut} on the other ${int(behind)}.`;
};

/** The MIC lead: what an MIC is, then datasets at the 90% bar, then the
 *  median dataset, then, with the baselines files, the constant beside it. */
export const micLead = (s: MicSummary, b?: MicBaselineSummary | null): string =>
  s.n === 0
    ? "No dataset had enough MIC values for MIC regression."
    : `The MIC (minimum inhibitory concentration) is the lowest drug level, in mg/L, that stops the bacterium growing. Labs test levels that double at each step, and a predicted MIC within one step of the measured one counts as essential agreement. For ${int(s.nAbove90)} of ${plural(s.n, "dataset")}, at least 90% of exact MICs are predicted within one doubling dilution. The median dataset reaches ${pct(s.median)}.${
        b === null || b === undefined || b.covered === 0 ? "" : ` ${micConstantWords(b)}`
      }`;

/** The model beside a constant MIC from the training folds, as figures. */
export const micConstantWords = (b: MicBaselineSummary): string => {
  const over = b.covered === b.n ? `the ${int(b.n)} datasets` : `${int(b.covered)} of the ${int(b.n)} datasets, the ones with a baselines file,`;
  const lead =
    b.medianLead === null
      ? ""
      : signedWords(b.medianLead) === "level with"
        ? `, the model is level with its dataset's constant at the median,`
        : `, the model is ${signedWords(b.medianLead)} its dataset's constant by a median of ${points(b.medianLead)},`;
  return `Set beside a constant MIC taken from each training fold (the lower median of its exact MICs) and scored on the same exact MICs, over ${over} the median agreement is ${pct(b.medianModel)} for the model and ${pct(b.medianConstant)} for the constant${lead} and the model is not above the constant on ${int(b.notAbove)} of ${int(b.covered)}.${
    b.unconfirmed === 0 ? "" : ` On ${int(b.unconfirmed)} of them the held-out predictions do not confirm the rebuilt folds.`
  }`;
};

/** "above" or "below" a constant, and "level with" it for a lead that
 *  shows as 0.0 points. */
const signedWords = (lead: number): string => (points(lead) === "0.0 points" ? "level with" : lead > 0 ? "above" : "below");

// ---- data ------------------------------------------------------------------------

/** Counts side by side, each over its unit. A slide sets them larger. */
const StatGrid = ({ stats, large = false }: { stats: readonly { value: number; unit: string }[]; large?: boolean }) => (
  <ol className={`grid grid-cols-2 gap-x-6 md:grid-cols-4 ${large ? "gap-y-8" : "gap-y-5"}`}>
    {stats.map((s) => (
      <li key={s.unit} className="min-w-0">
        <div className={`font-semibold tabular-nums text-ink ${large ? "text-stat sm:text-[2.75rem] sm:leading-[3rem] sm:tracking-tight" : "text-stat"}`}>{int(s.value)}</div>
        <div className={`mt-1 text-muted-text ${large ? "text-note sm:text-body" : "text-note"}`}>{s.unit}</div>
      </li>
    ))}
  </ol>
);

const TH = "px-2 py-2 text-tiny font-medium text-blue";

interface TableGroup {
  /** The group's name on a row of its own; none when the table has one group. */
  title?: string;
  rows: readonly { key: string; name: string; cells: readonly string[] }[];
}

/** A small table: a name column, then right-aligned numbers. The page sets
 *  it in a scroll frame, and a table of five or more columns keeps a width
 *  its column heads can be read at, so a phone scrolls it sideways instead
 *  of squeezing each head into a column of single words. A slide draws it
 *  bare and a size up, since a slide has no control of its own. */
const NumberTable = ({ label, head, groups, slide = false }: { label: string; head: readonly string[]; groups: readonly TableGroup[]; slide?: boolean }) => {
  const table = (
    <table
      aria-label={slide ? label : undefined}
      className={`w-full border-collapse ${slide ? "text-control sm:text-body" : head.length > 4 ? "min-w-[34rem] text-control" : "text-control"}`}
    >
      <thead>
        <tr className="border-b border-hair">
          {head.map((h, i) => (
            <th key={h} scope="col" className={`${TH} ${i === 0 ? "text-left" : "text-right"}`}>
              {h}
            </th>
          ))}
        </tr>
      </thead>
      {groups.map((g, at) => (
        <tbody key={g.title ?? at}>
          {g.title === undefined ? null : (
            <tr className="border-b border-hair">
              <th scope="rowgroup" colSpan={head.length} className="px-2 pb-1.5 pt-4 text-left text-tiny font-medium text-muted-text">
                {g.title}
              </th>
            </tr>
          )}
          {g.rows.map((r) => (
            <tr key={r.key} className="border-b border-hair">
              <th scope="row" className="px-2 py-1 text-left font-normal">
                {r.name}
              </th>
              {r.cells.map((c, i) => (
                <td key={head[i + 1] ?? i} className="px-2 py-1 text-right tabular-nums">
                  {c}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      ))}
    </table>
  );
  return <div className="max-w-[44rem]">{slide ? table : <ScrollFrame label={label}>{table}</ScrollFrame>}</div>;
};

/** A difference of two shares as a signed number of points: "+3.1", "−0.4". */
const signedPoints = (diff: number | null): string => (diff === null ? "–" : `${diff < 0 ? "−" : "+"}${Math.abs(diff * 100).toFixed(1)}`);

/** The four counts the reports rest on, each with its unit. The deck shows
 *  them static; the page gives each its source in CorpusTiles. */
export const CorpusFigure = ({ manifest, large = false }: { manifest: Manifest; large?: boolean }) => {
  const f = manifest.funnel;
  const stages = [
    { value: f.pairs_reported, unit: "Genome and antibiotic pairs with a reported R or S call" },
    { value: f.genomes_passing_qc, unit: "Genomes that passed QC" },
    { value: sum(manifest.species.map((s) => s.genomes_analyzed)), unit: "Genomes analyzed" },
    { value: manifest.datasets.length, unit: manifest.datasets.length === 1 ? "Dataset with a report" : "Datasets with a report" },
  ];
  return <StatGrid stats={stages} large={large} />;
};

/** A tile's action: visible words, a 44px target, and an arrow that says
 *  where it goes. The disclosure button reads as a control, not a link. */
const ACTION = `inline-flex min-h-11 items-center gap-1.5 text-control font-medium ${LINK}`;
const DISCLOSE = `inline-flex min-h-11 items-center gap-1.5 rounded-sm text-control font-medium text-blue transition-colors duration-fast ease-out hover:text-ink ${FOCUS_RING}`;

/** Each species' reports and genomes: the selected genomes it contributes
 *  beside its genomes with any label, a different and larger denominator. */
export const SpeciesCounts = ({ manifest, nav, id }: { manifest: Manifest; nav?: Navigator; id: string }) => {
  const rows = manifest.species.filter((s) => s.datasets_curated > 0 || s.genomes_analyzed > 0);
  const analyzed = rows.filter((s) => s.genomes_analyzed > 0);
  const waiting = rows.filter((s) => s.genomes_analyzed === 0);
  const reports = (s: (typeof rows)[number]) =>
    s.datasets_reported === s.datasets_curated ? int(s.datasets_reported) : `${int(s.datasets_reported)} of ${int(s.datasets_curated)}`;
  return (
    <div id={id} className="mt-6">
      <ScrollFrame label="Genomes by species">
        <table className="w-full border-collapse text-control">
          <thead>
            <tr className="border-b border-hair">
              <th scope="col" className={`${TH} text-left`}>
                Species
              </th>
              <th scope="col" className={`${TH} text-right`}>
                Reports
              </th>
              <th scope="col" className={`${TH} text-right`}>
                Genomes analyzed
              </th>
              <th scope="col" className={`${TH} text-right`}>
                Genomes with any label
              </th>
            </tr>
          </thead>
          <tbody>
            {analyzed.map((s) => (
              <tr key={s.slug} className="border-b border-hair">
                <th scope="row" className="px-2 py-1 text-left font-normal">
                  <a
                    href={routeHref({ view: "species", species: s.slug, dataset: null })}
                    onClick={nav === undefined ? undefined : inApp(() => nav.go({ view: "species", species: s.slug }))}
                    className={`ui-control-target inline-flex items-center italic ${LINK}`}
                  >
                    {s.species}
                  </a>
                </th>
                <td className="px-2 py-1 text-right tabular-nums">{reports(s)}</td>
                <td className="px-2 py-1 text-right tabular-nums">{int(s.genomes_analyzed)}</td>
                <td className="px-2 py-1 text-right tabular-nums">{int(s.genomes_labeled)}</td>
              </tr>
            ))}
          </tbody>
          {waiting.length === 0 ? null : (
            <tbody>
              <tr className="border-b border-hair">
                <th scope="rowgroup" colSpan={4} className="px-2 pb-1.5 pt-4 text-left text-tiny font-medium text-muted-text">
                  Not analyzed in this run
                </th>
              </tr>
              {waiting.map((s) => (
                <tr key={s.slug} className="border-b border-hair text-muted-text">
                  <th scope="row" className="px-2 py-1.5 text-left font-normal italic">
                    {s.species}
                  </th>
                  <td className="px-2 py-1.5 text-right tabular-nums">{`0 of ${int(s.datasets_curated)}`}</td>
                  <td className="px-2 py-1.5 text-right">None</td>
                  <td className="px-2 py-1.5 text-right tabular-nums">{int(s.genomes_labeled)}</td>
                </tr>
              ))}
            </tbody>
          )}
        </table>
      </ScrollFrame>
      <p className="type-note mt-2">
        A genome with any label has an R or S label for at least one drug, including labels worked out from an MIC. A report&apos;s cohort, the genomes it scores, is smaller:
        the selected genomes with a reported R or S call and no conflicting call for its drug.
      </p>
    </div>
  );
};

/** The four counts with a way into each: the curation steps behind the
 *  first two, the species behind the genomes, and every report. Native links
 *  and one disclosure button, each with its words in view. */
const CorpusTiles = ({ manifest, nav }: { manifest: Manifest; nav: Navigator }) => {
  const [open, setOpen] = useState(false);
  const tableId = useId();
  const f = manifest.funnel;
  const analyzed = sum(manifest.species.map((s) => s.genomes_analyzed));
  const corpus = (label: string, anchor: string) => (
    <a href={dataHref(anchor)} onClick={inApp(() => openDataAt(nav, anchor))} className={ACTION}>
      {label}
      <span aria-hidden="true">→</span>
    </a>
  );
  const tiles: { value: number; unit: string; action: ReactNode }[] = [
    { value: f.pairs_reported, unit: `genome and antibiotic pairs with a reported R or S call, from ${int(f.records)} BV-BRC records`, action: corpus("See pair curation", "m-funnel") },
    { value: f.genomes_passing_qc, unit: "genomes that passed QC", action: corpus("See QC outcomes", "m-funnel") },
    {
      value: analyzed,
      unit: "genomes analyzed",
      action: (
        <button type="button" aria-expanded={open} aria-controls={open ? tableId : undefined} onClick={() => setOpen((v) => !v)} className={DISCLOSE}>
          {open ? "Hide genomes by species" : "Show genomes by species"}
          <span aria-hidden="true">{open ? "↑" : "↓"}</span>
        </button>
      ),
    },
    {
      value: manifest.datasets.length,
      unit: manifest.datasets.length === 1 ? "dataset with a report" : "datasets with a report",
      action: (
        <a href={routeHref({ view: "datasets", species: null, dataset: null })} onClick={inApp(() => nav.go({ view: "datasets", species: null }))} className={ACTION}>
          Browse all report datasets
          <span aria-hidden="true">→</span>
        </a>
      ),
    },
  ];
  return (
    <div>
      <ul className="grid grid-cols-1 gap-x-8 gap-y-6 min-[480px]:grid-cols-2 lg:grid-cols-4">
        {tiles.map((t) => (
          <li key={t.unit} className="flex min-w-0 flex-col border-t border-hair pt-3">
            <span className="text-stat font-semibold tabular-nums text-ink">{int(t.value)}</span> <span className="mt-1 text-note text-muted-text">{t.unit}</span>{" "}
            <span className="mt-auto pt-1">{t.action}</span>
          </li>
        ))}
      </ul>
      {open ? <SpeciesCounts manifest={manifest} nav={nav} id={tableId} /> : null}
    </div>
  );
};

export const corpusFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const curated = sum(m.species.map((s) => s.datasets_curated));
  const { cap, capped } = selectionCap(m);
  return {
    id: "corpus",
    title: "Cohort",
    result: m.datasets.length === 0 ? `No dataset has a report yet; ${plural(curated, "dataset")} passed curation.` : cohortLead(m),
    figure: opts.page && opts.nav !== undefined ? <CorpusTiles manifest={m} nav={opts.nav} /> : <CorpusFigure manifest={m} large={!opts.page} />,
    caption: opts.page
      ? coverageNote(m)
      : `${capped ? `Selection is capped at ${int(cap)} genomes per species when more are eligible. ` : ""}${minimumSentence(classMinimum(m.datasets))}`,
    span: "unit",
  };
};

// ---- unseen lineages ---------------------------------------------------------------

/** Why a dataset has no lineage-held-out result, in words a reader can use;
 *  the pipeline's own sentence stays in its report. */
const UNPAIRED_WORDS: Record<string, { clause: string; label: string }> = {
  "Fold lacks a class": { clause: "a held-out test group (fold) would hold only resistant or only susceptible genomes", label: "A fold with only one call" },
  "Too few lineages": { clause: "there are too few lineages", label: "Too few lineages" },
  Unavailable: { clause: "the split could not run", label: "Split could not run" },
  none: { clause: "no reason is recorded", label: "No reason recorded" },
};

/** The datasets with a random-split result but no lineage-held-out one,
 *  counted by why, each name opening its report. */
const UnpairedNote = ({ rows, nav }: { rows: readonly CatalogRow[]; nav?: Navigator }) => {
  const unpaired = rows.filter((r) => r.best_random !== null && r.best_lineage === null);
  if (unpaired.length === 0) return null;
  const groups = new Map<string, CatalogRow[]>();
  unpaired.forEach((r) => {
    const k = splitReasonShort(r.lineage_unavailable_reason) ?? "none";
    groups.set(k, [...(groups.get(k) ?? []), r]);
  });
  const entries = [...groups.entries()].sort((a, b) => b[1].length - a[1].length);
  const words = (k: string) => UNPAIRED_WORDS[k] ?? UNPAIRED_WORDS.Unavailable!;
  const clauses = entries.map(([k, g]) => `${spelledLower(g.length)} because ${words(k).clause}`);
  return (
    <div className="prose-measure mt-3 space-y-1.5 text-note text-ink">
      <p>
        {spelled(unpaired.length, "dataset")} {unpaired.length === 1 ? "has" : "have"} no score with lineages held out and {unpaired.length === 1 ? "is" : "are"} left out of these medians
        {entries.length === 1 ? `, because ${words(entries[0]![0]).clause}` : `: ${listWords(clauses)}`}.
      </p>
      {entries.map(([k, g]) => (
        <p key={k}>
          <span className="text-muted-text">{words(k).label}: </span>
          {g.map((r, i) => (
            <span key={r.id}>
              {i > 0 ? ", " : null}
              {nav === undefined ? (
                datasetTitle(r)
              ) : (
                <a href={routeHref({ ...nav.route, dataset: r.id })} onClick={inApp(() => nav.openDataset(r.id))} className={LINK}>
                  {datasetTitle(r)}
                </a>
              )}
            </span>
          ))}
        </p>
      ))}
    </div>
  );
};

export const lineageFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const rows = m.datasets;
  const s = splitSummary(rows);
  const none = s.nLineage === 0 || s.medianGap === null;
  const byClass = opts.page ? classDropRows(rows, 5) : [];
  return {
    id: "lineage",
    title: "Lineage drop",
    result: opts.page || none ? lineageLead(s) : `${int(s.nLargeGap)} of ${plural(s.nLineage, "dataset")} lose more than 5 points of balanced accuracy when whole lineages are held out.`,
    figure: (fit: PagedFit) => (
      <div className="space-y-6">
        <GapSwarm rows={rows} height={fit.height} onOpen={opts.nav?.openDataset} />
        {opts.page && byClass.length >= 2 ? (
          <div>
            <h3 className="mb-2 text-control font-semibold text-ink">Drop by antibiotic class</h3>
            <SplitDumbbell
              rows={byClass}
              initialVisible={8}
              itemNoun="drug classes"
              ariaLabel="Random vs lineage-held-out median balanced accuracy by antibiotic class"
            />
            <p className="type-note mt-1.5">
              Each class row shows the medians on both splits beside the median of each dataset&apos;s own drop; coral marks a median drop of 5 points or more.
            </p>
          </div>
        ) : null}
      </div>
    ),
    caption: none
      ? "The lineage split holds out whole lineages, so no test genome has a near-identical relative in training."
      : `Each dot is one dataset: its balanced accuracy on random splits minus its balanced accuracy with whole lineages held out, for ${BEST_LEARNER_WORDS}. Balanced accuracy is the mean of sensitivity and specificity, and a dot further right lost more.${
          opts.page ? "" : ` Medians: ${pct(s.medianRandom)} random, ${pct(s.medianLineage)} lineage, ${((s.medianGap ?? 0) * 100).toFixed(1)} points lost.`
        }`,
    notesFold:
      opts.page && (rows.some((r) => r.best_random !== null && r.best_lineage === null) || s.nNoBest > 0)
        ? {
            label: "Datasets without a lineage split",
            body: (
              <>
                <UnpairedNote rows={rows} nav={opts.nav} />
                {s.nNoBest > 0 ? <p className="prose-measure mt-1.5 text-note text-ink">{noBestWords(s.nNoBest).trim()}</p> : null}
              </>
            ),
          }
        : undefined,
    span: "wide",
  };
};

// ---- the five learners ---------------------------------------------------------------

/** The best learner's row name in a table of learners. */
const PICK_ROW = "Best learner for each dataset";

/** The learner with the highest median score with lineages held out when it
 *  is used alone for every dataset. Only a learner scored on every isolate
 *  of every dataset stands here: its median covers the same isolates as the
 *  best learner's. Null when no learner does. */
const strongestAlone = (s: LearnerSummary): LearnerRow | null =>
  s.rows.reduce<LearnerRow | null>((top, r) => (r.nNoCall === 0 && r.medianLineage !== null && r.medianLineage > (top?.medianLineage ?? -Infinity) ? r : top), null);

/** The learners lead: how the best learner is picked, its median with
 *  lineages held out, then the strongest single learner beside it, in
 *  medians and in datasets. */
export const learnersLead = (s: LearnerSummary, split: SplitSummary): string => {
  if (split.nLineage === 0 || split.medianLineage === null) return "No dataset has a lineage-held-out result yet.";
  const pick = `Each dataset's best learner is the one of ${spelledLower(FITTED.length)} with the highest random-split score among those scored on every isolate. A learner's score with lineages held out takes no part in that pick. With lineages held out, the best learner's median balanced accuracy is ${pct(split.medianLineage)} over ${plural(split.nLineage, "dataset")}.`;
  const top = strongestAlone(s);
  if (top === null) return pick;
  const name = learnerInSentence(top.learner);
  const over = top.n === split.nLineage ? "" : ` over ${plural(top.n, "dataset")}`;
  return `${pick} For the ${name}, used alone for every dataset, that median is ${pct(top.medianLineage)}${over}. The best learner scores higher than the ${name} on ${int(top.bestHigher)} of ${plural(top.nBest, "dataset")} and lower on ${int(top.bestLower)}.`;
};

/** A slide's one sentence for the learners: the two medians side by side. */
const learnersHeadline = (s: LearnerSummary, split: SplitSummary): string => {
  const top = strongestAlone(s);
  if (top === null || split.medianLineage === null) return learnersLead(s, split);
  return `With lineages held out, the median score is ${pct(split.medianLineage)} for each dataset's best learner and ${pct(top.medianLineage)} for the ${learnerInSentence(top.learner)} used alone.`;
};

/** A median drop in points; a minus sign when the lineage score is the higher one. */
const dropPoints = (gap: number | null): string => (gap === null ? "–" : `${gap < 0 ? "−" : ""}${Math.abs(gap * 100).toFixed(1)}`);

/** Each learner's medians on both tests under the best learner's. The page
 *  adds each row's dataset count and its median drop. */
const LearnersTable = ({ summary, split, page }: { summary: LearnerSummary; split: SplitSummary; page: boolean }) => {
  const cells = (n: number, random: number | null, lineage: number | null, gap: number | null): string[] =>
    page ? [int(n), pct(random), pct(lineage), dropPoints(gap)] : [pct(random), pct(lineage)];
  return (
    <NumberTable
      label="Median balanced accuracy by learner"
      head={page ? ["Learner", "Datasets", "Random split", "Lineages held out", "Median drop, points"] : ["Learner", "Random split", "Lineages held out"]}
      groups={[
        {
          rows: [
            { key: "best", name: PICK_ROW, cells: cells(split.nLineage, split.medianRandom, split.medianLineage, split.medianGap) },
            ...summary.rows.map((r) => ({ key: r.learner, name: LEARNER_NAME[r.learner], cells: cells(r.n, r.medianRandom, r.medianLineage, r.medianGap) })),
          ],
        },
      ]}
      slide={!page}
    />
  );
};

/** The best learner against each learner used alone, dataset by dataset,
 *  with lineages held out. */
const PickAgainstEach = ({ summary }: { summary: LearnerSummary }) => (
  <>
    <NumberTable
      label="The best learner against each learner used alone"
      head={["Learner used alone", "Datasets", "Best learner higher", "Best learner lower", "Same score", "Median lead of the best learner, points"]}
      groups={[
        {
          rows: summary.rows.map((r) => ({
            key: r.learner,
            name: LEARNER_NAME[r.learner],
            cells: [int(r.nBest), int(r.bestHigher), int(r.bestLower), int(r.nBest - r.bestHigher - r.bestLower), signedPoints(r.medianBestLead)],
          })),
        },
      ]}
    />
    <p className="type-note mt-2">
      Each row counts the datasets where the best learner and that learner both have a score with lineages held out. Where that learner is itself the best learner, the two
      score the same. The lead is the best learner&apos;s score minus that learner&apos;s, and a minus sign means that learner scores higher.
    </p>
  </>
);

export const learnersFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const rows = m.datasets;
  const s = learnerSummary(rows);
  const split = splitSummary(rows);
  const none = split.nLineage === 0;
  const partial = s.rows.filter((r) => r.nNoCall > 0);
  const others = s.nBest - s.bestAlsoTops;
  const learnerDumbbells = [
    {
      key: "best",
      label: PICK_ROW,
      before: split.medianRandom,
      after: split.medianLineage,
      delta: split.medianGap === null ? null : -split.medianGap,
      countText: `${int(split.nLineage)} datasets`,
    },
    ...s.rows.map((r) => ({
      key: r.learner,
      label: LEARNER_NAME[r.learner],
      before: r.medianRandom,
      after: r.medianLineage,
      delta: r.medianGap === null ? null : -r.medianGap,
      countText: `${int(r.n)} datasets`,
    })),
  ];
  return {
    id: "learners",
    title: "Learners",
    result: opts.page ? learnersLead(s, split) : learnersHeadline(s, split),
    figure: none ? null : opts.page ? (
      <div className="space-y-6">
        <SplitDumbbell rows={learnerDumbbells} ariaLabel="Random vs lineage-held-out median balanced accuracy by learner" />
        <LearnersTable summary={s} split={split} page={opts.page} />
      </div>
    ) : (
      <LearnersTable summary={s} split={split} page={opts.page} />
    ),
    caption: none
      ? "The table sets each learner, used alone for every dataset, beside the best learner picked for each dataset."
      : opts.page
        ? "Each row is a median over the datasets with a score on both tests. The first row picks a learner for each dataset by its random-split score, so its random-split median is read on the folds that picked it, and every other row uses one learner for all datasets. The drop is the median of each dataset's own drop from the random split to held-out lineages; coral marks a median drop of 5 points or more."
        : "Median balanced accuracy over the datasets scored on both tests. The first row picks a learner for each dataset by its random-split score, and every other row uses one learner for all datasets.",
    notesFold:
      opts.page && !none && (s.nBest > 0 || partial.length > 0)
        ? {
            label: "Notes on learner picks and no-calls",
            body: (
              <div className="prose-measure space-y-1.5 text-note text-ink">
                {s.nBest > 0 ? (
                  <p>
                    With lineages held out, another learner scored on every isolate scores higher than the best learner on {int(others)} of {plural(s.nBest, "dataset")}, and by more
                    than {Math.round(CATALOG_CUTOFF * 100)} points on {int(s.otherAheadByCutoff)}. That count looks for the top learner after the lineage scores are known, which no pick
                    made beforehand can do.
                  </p>
                ) : null}
                {partial.length > 0 ? (
                  <p>
                    Some isolates get no call from {listWords(partial.map((r) => `${learnerInSentence(r.learner)} on ${int(r.nNoCall)} of ${plural(r.n, "dataset")}`))}. A score
                    there covers only the isolates that learner called, and on such a dataset it cannot be the best learner.
                  </p>
                ) : null}
              </div>
            ),
          }
        : undefined,
    span: "unit",
    more: opts.page && s.nBest > 0 ? { label: "Best learner against each learner", body: <PickAgainstEach summary={s} /> } : undefined,
  };
};

// ---- error rates against the bars ---------------------------------------------------

/** The bars lead: the two bars and whose they are, what they do not
 *  cover, why a rate is read with an interval, then
 *  the three outcomes of the best learner with lineages held out. */
export const barsLead = (b: BarSummary): string => {
  if (b.n === 0) return "No dataset has both error rates with lineages held out yet.";
  const rest = b.open === 0 ? "" : ` The other ${int(b.open)} ${b.open === 1 ? "has" : "have"} too few genomes to tell.`;
  return `The site reads VME against ${barWords(BARS.vme)} and ME against ${barWords(BARS.me)}, limits taken from FDA's 2009 guidance for growth-based susceptibility test systems. ${BARS_SCOPE} A rate counted on few genomes can sit under its bar by chance, so each rate is read with its 95% interval. With lineages held out, the best learner is shown to meet both bars on ${int(b.meets)} of ${plural(b.n, "dataset")} and shown to miss at least one on ${int(b.misses)}.${rest}`;
};

/** The guidance's own acceptance wording, its limits computed from
 *  GUIDANCE_WORDING: "a VME interval with its upper end under 7.5% and its
 *  lower end under 1.5%, and an ME rate under 3%". */
export const WORDING_LIMITS = `a VME interval with its upper end under ${limitPct(GUIDANCE_WORDING.vmeUpper)} and its lower end under ${limitPct(GUIDANCE_WORDING.vmeLower)}, and an ME rate under ${limitPct(GUIDANCE_WORDING.meRate)}`;

/** The bars note's paragraph on the guidance's own wording: what it asks,
 *  the best learner's count by it on each split, and the M. tuberculosis
 *  datasets among those, whose anti-mycobacterial drugs the guidance
 *  excludes. Null when neither split has a dataset with both rates. */
export const wordingNote = (lineage: WordingSummary, random: WordingSummary): string | null => {
  if (lineage.n === 0 && random.n === 0) return null;
  const parts = [
    lineage.n > 0 ? `${int(lineage.meets)} of ${plural(lineage.n, "dataset")} with lineages held out` : null,
    random.n > 0 ? `${int(random.meets)} of ${lineage.n > 0 ? int(random.n) : plural(random.n, "dataset")} on random splits` : null,
  ].filter((p): p is string => p !== null);
  const meets = lineage.meets + random.meets;
  const tb = lineage.tuberculosis + random.tuberculosis;
  const tbWords = [lineage.n > 0 ? `${int(lineage.tuberculosis)} with lineages held out` : null, random.n > 0 ? `${int(random.tuberculosis)} on random splits` : null].filter(
    (p): p is string => p !== null,
  );
  const among =
    meets === 0
      ? "."
      : tb === 0
        ? ", and no M. tuberculosis dataset is among them."
        : `. Of those, ${listWords(tbWords)} ${tb === 1 ? "is an M. tuberculosis dataset" : "are M. tuberculosis datasets"}, and the guidance excludes anti-mycobacterial drugs.`;
  return `The guidance's own acceptance wording asks less than this screen: ${WORDING_LIMITS}. Read that way, the best learner meets on ${parts.join(" and on ")}${among} This reading was added after the results were read. The guidance does not cover tests that read resistance from a genome, so neither reading is a regulatory test.`;
};

/** Every learner against the bars, on both tests, with the count by the
 *  guidance's own wording beside the screen's three outcomes. */
const BarsTable = ({ rows }: { rows: readonly CatalogRow[] }) => {
  const whos: readonly Who[] = ["best", ...FITTED];
  const group = (scheme: "lineage" | "random", title: string): TableGroup => ({
    title,
    rows: whos.map((who) => {
      const b = barSummary(rows, who, scheme);
      const w = wordingSummary(rows, who, scheme);
      return {
        key: `${scheme}-${who}`,
        name: who === "best" ? PICK_ROW : LEARNER_NAME[who],
        cells: [int(b.n), int(b.meets), int(b.misses), int(b.open), int(w.meets)],
      };
    }),
  });
  return (
    <>
      <NumberTable
        label="Each learner against the bars"
        head={["Learner", "Datasets", "Shown to meet both", "Shown to miss at least one", "Too few genomes to tell", "Meets the guidance's wording"]}
        groups={[group("lineage", "Lineages held out"), group("random", "Random split")]}
      />
      <p className="type-note mt-2">
        Datasets counts those where the learner has both error rates on that test. A rate is counted over the genomes the learner called, so a learner that gives no call for
        some isolates is read on fewer. The last column reads the same counts by the guidance&apos;s own acceptance wording, given in the notes above; that reading was added
        after the results were read.
      </p>
    </>
  );
};

export const barsFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const rows = m.datasets;
  const b = barSummary(rows, "best", "lineage");
  const random = barSummary(rows, "best", "random");
  const rule = barSummary(rows, "catalog", "lineage");
  const wording = wordingSummary(rows, "best", "lineage");
  const wordingRandom = wordingSummary(rows, "best", "random");
  const guidance = wordingNote(wording, wordingRandom);
  const atFloor = atZeroMissFloor(rows);
  const bars = `VME ${barWords(BARS.vme)}, ME ${barWords(BARS.me)}`;
  return {
    id: "bars",
    title: "Error screen",
    result:
      opts.page || b.n === 0
        ? barsLead(b)
        : `With lineages held out, the best learner is shown to meet both bars, a research screen adapted from FDA guidance for growth-based tests, on ${int(b.meets)} of ${plural(b.n, "dataset")} and shown to miss at least one on ${int(b.misses)}.`,
    figure:
      b.n === 0 ? null : (
        <WholePartsBar
          wholeLabel="Datasets tested with lineages held out"
          total={b.n}
          parts={[
            { key: "meets", label: "Shown to meet both", count: b.meets, tone: "live" },
            { key: "misses", label: "Shown to miss at least one", count: b.misses, tone: "coral" },
            { key: "open", label: "Too few genomes to tell", count: b.open, tone: "neutral", hatched: true },
          ]}
        />
      ),
    caption: opts.page
      ? `Bars: ${bars}. A dataset is shown to meet both when the exact 95% interval (Clopper-Pearson) of each rate lies at or under its bar, and shown to miss one when either interval lies over its bar.`
      : `Shown to meet: the exact 95% interval of each rate lies at or under its bar (${bars}). Shown to miss: the interval of either rate lies over its bar.${
          wording.n === 0 ? "" : ` By the guidance's own wording, read after the results, it meets on ${int(wording.meets)}.`
        }`,
    note: opts.page && b.n > 0 && guidance !== null ? <p className="prose-measure mt-3 text-note text-ink">{guidance}</p> : undefined,
    notesFold:
      opts.page && b.n > 0
        ? {
            label: "Random split, sample floor, and rule counts",
            body: (
              <div className="prose-measure space-y-1.5 text-note text-ink">
                {random.n > 0 ? (
                  <p>
                    On random splits the same reading shows the best learner to meet both bars on {int(random.meets)} of {plural(random.n, "dataset")} and to miss at least one on{" "}
                    {int(random.misses)}.{random.open === 0 ? "" : ` The other ${int(random.open)} ${random.open === 1 ? "has" : "have"} too few genomes to tell.`}
                  </p>
                ) : null}
                {b.openAtBars > 0 ? (
                  <p>
                    On {int(b.openAtBars)} of the {int(b.open)} with too few genomes, both rates as printed are at or under their bars. The Datasets table marks each printed rate
                    against its bar, so {b.openAtBars === 1 ? "that dataset reads" : "those datasets read"} as meeting both there. An interval still reaches over a bar.
                  </p>
                ) : null}
                <p>
                  A learner that misses no resistant genome still needs at least {int(ZERO_MISS_FLOOR)} resistant genomes before its interval lies under the VME bar. {int(atFloor)} of{" "}
                  {plural(rows.length, "dataset")} {atFloor === 1 ? "has" : "have"} that many. The interval treats each genome as an independent draw, which related genomes are not, so the true interval is likely wider.
                </p>
                {rule.n > 0 ? (
                  <p>
                    Read the same way, the known-gene rule is shown to meet both bars on {int(rule.meets)} of {plural(rule.n, "dataset")} with a rule and shown to miss at least one on{" "}
                    {int(rule.misses)}.
                  </p>
                ) : null}
              </div>
            ),
          }
        : undefined,
    span: "unit",
    more: opts.page && b.n > 0 ? { label: "Each learner against the bars", body: <BarsTable rows={rows} /> } : undefined,
  };
};

// ---- known-gene rules ----------------------------------------------------------------

/** A group of rule scores in words: "Under 55%", "55% to under 70%", "85% or more". */
const bandName = (b: RuleBand): string =>
  b.from === -Infinity ? `Under ${pct(b.to, 0)}` : b.to === Infinity ? `${pct(b.from, 0)} or more` : `${pct(b.from, 0)} to under ${pct(b.to, 0)}`;

/** The rules in four groups by their own score: how many keep up with the
 *  best learner in each, and by how much the learner leads. */
const RuleBands = ({ bands }: { bands: readonly RuleBand[] }) => {
  const cut = Math.round(CATALOG_CUTOFF * 100);
  return (
    <>
      <NumberTable
        label="Known-gene rules grouped by their own balanced accuracy"
        head={["Rule's own balanced accuracy", "Datasets", "With a lineage result", `Within ${cut} points or ahead`, `Behind by more than ${cut}`, "Median lead of the best learner, points"]}
        groups={[
          {
            rows: bands.map((b) => ({
              key: bandName(b),
              name: bandName(b),
              cells: [int(b.datasets), int(b.compared), int(b.ruleHolds), int(b.ruleBehind), signedPoints(b.medianLearnerLead)],
            })),
          },
        ]}
      />
      <p className="type-note mt-2">
        A rule that calls every genome one way scores exactly 50%, a coin toss, so the first group ends just above that, at {pct(bands[0]?.to, 0)}. The last three columns count
        the datasets with a lineage-held-out result. The lead is the best learner&apos;s balanced accuracy with lineages held out minus the rule&apos;s, and a minus sign means
        the rule scores higher.
      </p>
    </>
  );
};

/** The two ends of the rule groups in one paragraph: the rules that score
 *  highest and lowest on their own, each against the best learner. */
const RuleEnds = ({ bands }: { bands: readonly RuleBand[] }) => {
  const low = bands[0];
  const high = bands[bands.length - 1];
  if (low === undefined || high === undefined || low === high || low.compared === 0 || high.compared === 0) return null;
  const cut = Math.round(CATALOG_CUTOFF * 100);
  const most = pct(1 - UNIFORM_SHARE, 0);
  return (
    <p>
      Rules that score {pct(high.from, 0)} or more on their own are within {cut} points of the best learner or ahead on {int(high.ruleHolds)} of {plural(high.compared, "dataset")}.
      Rules that score under {pct(low.to, 0)} trail by more than {cut} points on {int(low.ruleBehind)} of {int(low.compared)}.
      {low.uniform.resistant + low.uniform.susceptible > 0
        ? ` Of the ${plural(low.datasets, "rule")} under ${pct(low.to, 0)}, ${int(low.uniform.resistant)} call at least ${most} of susceptible isolates resistant and ${int(low.uniform.susceptible)} call at least ${most} of resistant isolates susceptible.`
        : ""}
    </p>
  );
};

export const catalogFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const rows = m.datasets;
  const c = catalogSummary(rows);
  const cut = Math.round(CATALOG_CUTOFF * 100);
  const classes = classRows(rows);
  const matching = classes.filter((k) => k.verdict === "catalog").length;
  const noRuleClasses = classes.filter((k) => k.verdict === "no-rule").length;
  const ruled = classes.length - noRuleClasses;
  const noRule = rows.length - c.nWithRule;
  const unpaired = c.nWithRule - c.nCompared;
  const noBest = rows.filter((r) => r.catalog !== null && r.best_learner === null).length;
  const bands = ruleBands(rows);
  return {
    id: "catalog",
    title: "Known-gene rules",
    result:
      opts.page || c.nCompared === 0 ? catalogLead(c) : `Known-gene rules are within ${cut} points or ahead of the best learner on ${int(c.within.get(CATALOG_CUTOFF) ?? 0)} of ${plural(c.nCompared, "dataset")}.`,
    // On the page the plot may grow past its default size where the unit has room.
    figure: (fit: PagedFit) => (
      <div className="space-y-5">
        {opts.page && c.nCompared > 0 ? (
          <WholePartsBar
            compact
            wholeLabel="Known-gene rules vs best learner (lineages held out)"
            total={c.nCompared}
            parts={[
              { key: "ahead", label: `Ahead by >${cut} pts`, count: c.regions.ahead, tone: "ink" },
              { key: "within", label: `Within ${cut} pts`, count: c.regions.within, tone: "neutral" },
              { key: "behind", label: `Behind by >${cut} pts`, count: c.regions.behind, tone: "subtle" },
            ]}
          />
        ) : null}
        <CatalogScatter rows={rows} height={fit.height ?? (opts.page ? 640 : undefined)} onOpen={opts.nav?.openDataset} />
      </div>
    ),
    // A slide says the same in fewer lines, so a phone's plot keeps the size
    // its 12px labels need.
    caption: opts.page
      ? "Each mark is one dataset: the known-gene rule's balanced accuracy against the best learner's with whole lineages held out. GRM finds the catalog's acquired genes with its own k-mer matching and applies its own drug rules. It does not run the AMRFinderPlus program or test point mutations, so resistance from a point mutation counts against a rule."
      : "One mark per dataset. GRM's own k-mer matching finds the catalog's acquired genes for its own drug rules; it does not run AMRFinderPlus or test point mutations.",
    notesFold: opts.page
      ? {
          label: "Rule coverage and drug-class notes",
          body: (
            <div className="prose-measure space-y-1.5 text-note text-ink">
              {noRule + unpaired + noBest > 0 ? (
                <p>
                  {[
                    ...(noRule > 0 ? [`${plural(noRule, "dataset")} ${noRule === 1 ? "tests a drug" : "test drugs"} with no acquired-gene rule`] : []),
                    ...(unpaired > 0 ? [`${plural(unpaired, "dataset")} with a rule ${unpaired === 1 ? "has" : "have"} no lineage-held-out result`] : []),
                  ].join(", and ")}
                  {noRule + unpaired > 0 ? `; ${noRule + unpaired === 1 ? "it is" : "they are"} not drawn.` : ""}
                  {noBestWords(noBest, " with a rule")}
                </p>
              ) : null}
              {ruled > 0 ? (
                <p>
                  By drug class, a group of antibiotics that work the same way, the median dataset&apos;s rule is within {cut} points of the best learner in {int(matching)} of {plural(ruled, "class", "classes")} with a rule
                  {noRuleClasses > 0 ? `; ${plural(noRuleClasses, "class", "classes")} ${noRuleClasses === 1 ? "has" : "have"} no acquired-gene rule` : ""}.
                </p>
              ) : null}
              <RuleEnds bands={bands} />
            </div>
          ),
        }
      : undefined,
    span: "unit",
    more: opts.page && c.nCompared > 0 ? { label: "Rules grouped by their own score", body: <RuleBands bands={bands} /> } : undefined,
  };
};

// ---- lead PCR panel -------------------------------------------------------------------

const PANEL_TOP = 2 * 16 + 8;
const PANEL_AXIS = 22;
/** A slide's rows never get shorter than this; labels keep their 12px. */
const PANEL_ROW_MIN = 18;
const PANEL_ROW_MAX = 30;
/** The continuation line under a figure that spans several slides. */
const PAGER_H = 24;

/** The lead panel's datasets, one row each: the filled mark is the share of
 *  resistant isolates with a panel call whose genome carries a target, the
 *  ring the share the best learner calls resistant, with both pooled shares
 *  as reference lines. On a slide too short for every row at the minimum row
 *  height, the rows continue onto further slides: each page draws its share
 *  of the rows against the same axis and the same pooled lines. */
export const PanelFigure = ({
  rows,
  height,
  onOpen,
  page,
  pages,
  onPages,
}: {
  rows: readonly PanelRowJoined[];
  height?: number;
  onOpen?(id: string): void;
  page?: number;
  pages?: number;
  onPages?(pages: number): void;
}) => {
  const frame = useRef<HTMLDivElement | null>(null);
  const legendRef = useRef<HTMLDivElement | null>(null);
  const width = useWidth(frame);
  const [legendH, setLegendH] = useState(28);
  useLayoutEffect(() => {
    const el = legendRef.current;
    if (el === null) return undefined;
    const read = () => setLegendH(el.offsetHeight);
    read();
    const observer = new ResizeObserver(read);
    observer.observe(el);
    return () => observer.disconnect();
  }, []);
  // The plot's height for rows, with or without the continuation line.
  const room = (continued: boolean) => (height ?? Infinity) - PANEL_TOP - PANEL_AXIS - legendH - (continued ? PAGER_H : 0);
  const needed = height === undefined || room(false) >= rows.length * PANEL_ROW_MIN ? 1 : Math.ceil(rows.length / Math.max(1, Math.floor(room(true) / PANEL_ROW_MIN)));
  // An unlaid box measures nothing, so it reports nothing.
  useEffect(() => {
    if (height !== undefined && height > 0) onPages?.(needed);
  }, [onPages, needed, height]);
  const count = Math.max(1, Math.min(pages ?? 1, rows.length));
  const per = Math.ceil(rows.length / count);
  const at = Math.min(Math.max(0, page ?? 0), count - 1);
  const shown = count === 1 ? rows : rows.slice(at * per, at * per + per);
  const p = pool(rows);
  const panelShare = share(p.caught, p.calledResistant);
  const modelShare = share(p.modelCaught, p.modelResistant);
  const maxRowLabelW = Math.max(220, ...rows.map((r) => labelWidth(datasetTitle(r)) + 4));
  const labelW = Math.min(maxRowLabelW, Math.floor(width * 0.5));
  const anyNeedsWrap = shown.some((r) => labelWidth(datasetTitle(r)) > labelW - 4);
  const rowH = height === undefined ? (anyNeedsWrap ? 34 : PANEL_ROW_MAX) : Math.max(PANEL_ROW_MIN, Math.min(PANEL_ROW_MAX, Math.floor(room(count > 1) / Math.max(shown.length, 1))));
  const canWrap = rowH >= 32;
  const plotTop = PANEL_TOP;
  const plotBottom = PANEL_TOP + shown.length * rowH;
  const x = linear([0, 1], [labelW + 10, width - 20]);
  const at01 = (r: PanelRowJoined) => ({ panel: share(r.caught, r.calledResistant), model: share(r.modelCaught, r.modelResistant) });
  const refs = placeLabels(
    [
      ...(panelShare === null ? [] : [{ key: "panel", text: `Pooled panel ${pct(panelShare)}`, x: x(panelShare), anchor: "end" as const }]),
      ...(modelShare === null ? [] : [{ key: "model", text: `Pooled learner ${pct(modelShare)}`, x: x(modelShare), anchor: "start" as const }]),
    ],
    width,
    2,
  );
  const first = count === 1 ? 1 : at * per + 1;
  const last = count === 1 ? rows.length : at * per + shown.length;
  // A deck's off-screen measuring copy draws the same plot with no keyboard
  // layer, so it adds no listbox or option to the page.
  const measuring = onPages !== undefined;
  const marks: ListMark[] = shown.map((r, i) => {
    const v = at01(r);
    return {
      key: r.dataset,
      x: x(v.panel ?? v.model ?? 0.5),
      y: plotTop + i * rowH + rowH / 2,
      tip: () => [
        { term: datasetTitle(r), text: `Catalog total ${int(r.resistant)} resistant. Panel calls on ${int(r.calledResistant)} resistant isolates. Targets found in ${r.caught === null ? "an unknown number" : int(r.caught)}${v.panel === null ? " (share unavailable)" : ` (${pct(v.panel)})`}. The learner calls ${int(r.modelCaught)} of ${int(r.modelResistant)} resistant${v.model === null ? " (share unavailable)" : ` (${pct(v.model)})`}.` },
        { source: `No probe call: ${noCallWords(r)}. ${coverageWords(r)}`.trim() },
      ],
    };
  });
  // Fit a row label inside `maxPx` without ever cutting the antibiotic name:
  // wrap to two lines ("species" / "vs antibiotic") when the row has height,
  // or shorten only the species on a single-line narrow slide.
  const fitRowLabel = (r: PanelRowJoined, maxPx: number): { lines: readonly string[]; cut: boolean } => {
    const full = datasetTitle(r);
    if (labelWidth(full) <= maxPx) return { lines: [full], cut: false };
    const sp = speciesName(r.species);
    const drugLine = `vs\u00a0${r.antibiotic}`;
    if (canWrap) {
      if (labelWidth(sp) <= maxPx) return { lines: [sp, drugLine], cut: false };
      let lo = 1;
      let hi = sp.length - 1;
      while (lo < hi) {
        const mid = Math.ceil((lo + hi) / 2);
        if (labelWidth(`${sp.slice(0, mid).trimEnd()}…`) <= maxPx) lo = mid;
        else hi = mid - 1;
      }
      return { lines: [`${sp.slice(0, lo).trimEnd()}…`, drugLine], cut: true };
    }
    const suffix = ` ${drugLine}`;
    if (labelWidth(`…${suffix}`) <= maxPx) {
      let lo = 0;
      let hi = sp.length - 1;
      while (lo < hi) {
        const mid = Math.ceil((lo + hi) / 2);
        if (labelWidth(`${sp.slice(0, mid).trimEnd()}…${suffix}`) <= maxPx) lo = mid;
        else hi = mid - 1;
      }
      const shortSp = lo > 0 ? `${sp.slice(0, lo).trimEnd()}…` : "…";
      return { lines: [`${shortSp}${suffix}`], cut: true };
    }
    return { lines: [drugLine], cut: true };
  };
  const plot = (
    <svg aria-hidden="true" width={width} height={plotBottom + PANEL_AXIS} className="block overflow-visible">
      <PlacedText labels={refs} top={0} />
      {panelShare !== null ? <RefLine x={x(panelShare)} y0={PANEL_TOP - 4} y1={plotBottom} /> : null}
      {modelShare !== null ? <RefLine x={x(modelShare)} y0={PANEL_TOP - 4} y1={plotBottom} /> : null}
      {shown.map((r, i) => {
        const v = at01(r);
        const cy = plotTop + i * rowH + rowH / 2;
        const fullTitle = datasetTitle(r);
        const fitted = fitRowLabel(r, labelW - 4);
        return (
          <g key={r.dataset} data-dataset={measuring ? undefined : r.dataset}>
            <line x1={labelW + 10} x2={width - 20} y1={cy} y2={cy} stroke="var(--chart-grid)" />
            <text x={labelW} y={fitted.lines.length === 2 ? cy - 3 : cy + 4} textAnchor="end" className={LABEL_CLASS}>
              {fitted.cut ? <title>{fullTitle}</title> : null}
              {fitted.lines.length === 2 ? (
                <>
                  <tspan x={labelW} dy={0}>
                    {fitted.lines[0]}
                  </tspan>
                  <tspan x={labelW} dy={14}>
                    {fitted.lines[1]}
                  </tspan>
                </>
              ) : (
                fitted.lines[0]
              )}
            </text>
            {v.panel !== null && v.model !== null ? <line x1={x(v.panel)} x2={x(v.model)} y1={cy} y2={cy} stroke="var(--chart-axis)" strokeWidth={2} /> : null}
            {v.model !== null ? <circle cx={x(v.model)} cy={cy} r={4.5} fill="rgb(var(--paper-pure))" stroke="var(--chart-mark)" strokeWidth={2} /> : null}
            {v.panel !== null ? <circle cx={x(v.panel)} cy={cy} r={4.5} fill="var(--chart-mark)" stroke="rgb(var(--paper-pure))" strokeWidth={1.5} /> : null}
          </g>
        );
      })}
      <AxisX x={x} y={plotBottom} height={0} values={ticks(0, 1, width < 480 ? 4 : 5)} format={(v) => `${Math.round(v * 100)}%`} />
    </svg>
  );
  return (
    <div ref={frame} className="min-w-0">
      {measuring ? (
        plot
      ) : (
        <MarkListbox
          label={`${rows[0]?.name ?? "Panel"} by dataset: target-found share against the learner's called-resistant share, ${count === 1 ? `${rows.length} datasets` : `datasets ${first} to ${last} of ${rows.length}`}. Arrow keys move between datasets; click or Enter to pin details; Escape clears.`}
          marks={marks}
          width={width}
          onOpen={onOpen === undefined ? undefined : (i) => onOpen(shown[i]!.dataset)}
        >
          {plot}
        </MarkListbox>
      )}
      <div ref={legendRef} className="flex flex-wrap gap-x-5 gap-y-1 pt-2 text-control text-ink">
        <span className="inline-flex items-center gap-1.5">
          <svg aria-hidden="true" width={12} height={12}>
            <circle cx={6} cy={6} r={4.5} fill="var(--chart-mark)" />
          </svg>
          Resistant isolates with a panel target
        </span>
        <span className="inline-flex items-center gap-1.5">
          <svg aria-hidden="true" width={12} height={12}>
            <circle cx={6} cy={6} r={4} fill="none" stroke="var(--chart-mark)" strokeWidth={2} />
          </svg>
          Called resistant by the best learner
        </span>
      </div>
      {count > 1 ? (
        <p data-continued="" className="flex h-6 items-end text-control text-muted-text">
          Datasets {int(first)}–{int(last)} of {int(rows.length)}
        </p>
      ) : null}
    </div>
  );
};

/** What a PCR panel is, ahead of the page's numbers. */
const PANEL_INTRO = "A PCR panel is a lab test that looks for a fixed list of resistance targets in a sample's DNA. GRM simulates it on each genome and sets it beside the best learner.";

export const panelsFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const lead = leadPanel(m);
  const evidence = opts.page ? { label: "All panel results", body: <PanelEvidence manifest={m} onOpen={opts.nav?.openDataset} /> } : undefined;
  if (lead === null) {
    return {
      id: "panels",
      title: "Simulated PCR panels",
      result: "No simulated PCR panel targets an analyzed drug yet.",
      figure: null,
      caption: "Panels cover carbapenems, extended-spectrum cephalosporins, methicillin, vancomycin, and colistin.",
      span: "unit",
      more: evidence,
    };
  }
  const p = pool(lead.rows);
  const found = share(p.caught, p.calledResistant);
  const called = share(p.modelCaught, p.modelResistant);
  const learner = lead.rows.every((r) => r.modelResistant === r.resistant) ? BEST_LEARNER_WORDS : "the best random-split learner";
  const shares = `The catalog lists ${int(p.resistant)} resistant isolates for ${lead.name}${opts.page ? ` across ${plural(p.datasets, "dataset")}` : ""}. The panel calls ${int(p.calledResistant)} of these. ${found === null ? "The target share is unavailable" : `${pct(found)} of those called carry a target`}. The best learner scores ${int(p.modelResistant)} resistant isolates${called === null ? " (share unavailable)" : ` and calls ${pct(called)} resistant`}.`;
  const references = found !== null && called !== null ? " Both lines show pooled shares."
    : found !== null ? " The line shows the pooled panel share."
    : called !== null ? " The line shows the pooled learner share." : "";
  return {
    id: "panels",
    title: "Simulated PCR panels",
    result: opts.page ? `${PANEL_INTRO} ${shares}` : shares,
    figure: (fit: PagedFit) => <PanelFigure rows={lead.rows} height={fit.height} onOpen={opts.nav?.openDataset} page={fit.page} pages={fit.pages} onPages={fit.onPages} />,
    caption: `Each row is one of ${int(p.datasets)} datasets.${references} Panel targets are found in assembled genomes by k-mer containment, in silico, meaning by computer with no lab test. The learner is ${learner}.${
      p.noCallResistant > 0 ? ` The panel share excludes ${plural(p.noCallResistant, "reported resistant isolate")} with no probe call.` : ""
    }${p.noCallIncomplete ? " No-call totals are unavailable." : ""} ${coverageWords(p)}${noBestWords(panelsWithoutBest(m), " with a simulated panel")}`.trim(),
    span: "unit",
    more: evidence,
    continues: true,
  };
};

// ---- MIC prediction ---------------------------------------------------------------------

export const micFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const rows = m.datasets;
  const s = micSummary(rows);
  const without = rows.length - s.n;
  const constants = opts.micConstants;
  const summary = constants === undefined ? null : micBaselineSummary(rows, constants);
  const b = summary !== null && summary.covered > 0 ? summary : null;
  const slide = `For ${int(s.nAbove90)} of ${plural(s.n, "dataset")}, at least 90% of exact MICs are predicted within one doubling dilution.`;
  return {
    id: "mic",
    title: "MIC",
    result:
      opts.page || s.n === 0
        ? micLead(s, b)
        : b === null
          ? slide
          : `${slide} A constant MIC from the training folds reaches a median of ${pct(b.medianConstant)} against the model's ${pct(b.medianModel)}; the model is not above it on ${int(b.notAbove)} of ${int(b.covered)}.`,
    figure:
      s.n === 0
        ? null
        : (fit: PagedFit) => (
            <div className="space-y-5">
              {opts.page ? <MicPlateStrip mode="agreement" label="Essential agreement on a broth dilution plate (±1 doubling well)" /> : null}
              <MicStrip rows={rows} height={fit.height} onOpen={opts.nav?.openDataset} constants={b === null ? undefined : constants} />
            </div>
          ),
    caption: `Each dot is one dataset: the share of its exact MICs predicted within one doubling dilution by a model fitted without that isolate (out of fold). The MIC folds are random and can put a k-mer-identical copy in training. An exact MIC is a single measured value, not a bound such as “≤0.25”.${
      b === null ? "" : " The solid line is the median over datasets of a constant MIC from each training fold, scored on the same exact MICs; each dataset's own constant is in its tooltip."
    } ${
      b === null
        ? "90% is the essential-agreement limit adapted from FDA's 2009 guidance for growth-based susceptibility test systems, as a research screen."
        : "90% is an adapted research screen, from the essential-agreement limit in FDA's 2009 guidance for growth-based susceptibility test systems, and the counts at 90% are a description read after the scores."
    }${opts.page ? "" : ` Median ${pct(s.median)}.`}`,
    notesFold:
      opts.page && without > 0
        ? {
            label: "Datasets without an MIC model",
            body: (
              <p className="prose-measure text-note text-ink">
                {plural(without, "dataset")} {without === 1 ? "has" : "have"} too few MICs for a model, which needs at least 100 isolates with an MIC, 50 of them exact.
              </p>
            ),
          }
        : undefined,
    span: "wide",
  };
};

// ---- newly deposited genomes ---------------------------------------------------------

/** Each population in a reader's words: inside a sentence, and as a panel's
 *  heading. The two are never added together. */
const POPULATION_WORDS: Record<PopulationSummary["id"], { genomes: string; heading: string }> = {
  primary: { genomes: "genomes from studies the cohorts do not hold", heading: "Genomes from studies the cohorts do not hold" },
  "same-study": { genomes: "new genomes from studies the cohorts already hold", heading: "New genomes from studies the cohorts already hold" },
};

const OUTSIDE_LEARNER_NAME: Record<OutsideLearner, string> = {
  scm: LEARNER_NAME.scm,
  cart: LEARNER_NAME.cart,
  lasso: `${LEARNER_NAME.lasso} (lasso)`,
  known_gene: "Known-gene rule",
};

/** The datasets read for a learner, and where it holds, in each population. */
const OutsideTable = ({ summaries }: { summaries: readonly PopulationSummary[] }) => (
  <NumberTable
    label="Datasets where each learner's figures hold"
    head={["Learner or rule", "Holds", "Datasets read"]}
    groups={summaries.map((s) => ({
      title: POPULATION_WORDS[s.id].heading,
      rows: OUTSIDE_LEARNERS.map((l) => ({ key: `${s.id}-${l}`, name: OUTSIDE_LEARNER_NAME[l], cells: [int(s.holds[l].holds), int(s.holds[l].read)] })),
    }))}
  />
);

export const outsideFinding = (m: Manifest, opts: FindingOptions): Finding => {
  const study = OUTSIDE_STUDY;
  const primary = populationSummary(populationById("primary"));
  const same = populationSummary(populationById("same-study"));
  const level = pct(study.confidence, 0);
  const rev = int(study.evaluation_revision);
  const index = new Map(m.datasets.map((d) => [d.id, d]));
  const named = new Map(study.populations.flatMap((p) => p.datasets.map((d) => [d.id, d] as const)));
  const titleOf = (id: string) => {
    const row = index.get(id) ?? named.get(id);
    return row === undefined ? id : datasetTitle(row);
  };
  const panels: OutsidePanel[] = [primary, same].map((s) => {
    const p = populationById(s.id);
    const n = s.holds.scm.read;
    return {
      key: s.id,
      heading: `${POPULATION_WORDS[s.id].heading}: ${plural(n, "dataset")}`,
      name: POPULATION_WORDS[s.id].genomes,
      points: { sensitivity: outsidePoints(p, "sensitivity"), specificity: outsidePoints(p, "specificity") },
    };
  });
  const hold = (s: PopulationSummary) => `${int(s.holds.scm.holds)} of ${int(s.holds.scm.read)}`;
  const c = primary.scm;
  return {
    id: "outside",
    title: "New studies",
    result: opts.page
      ? `Each report's final model was run, unchanged, on genomes newly added to the same public database. On ${int(primary.frozen)} ${POPULATION_WORDS.primary.genomes}, the set covering machine's sensitivity and specificity both hold on ${hold(primary)} datasets. On ${int(same.frozen)} ${POPULATION_WORDS["same-study"].genomes}, they hold on ${hold(same)}.`
      : `The set covering machine holds, neither sensitivity nor specificity reading below its report, on ${hold(primary)} datasets in the first group and ${hold(same)} in the second.`,
    figure: (fit: PagedFit) => (
      <OutsideScatter
        panels={panels}
        level={level}
        height={fit.height}
        titleOf={titleOf}
        onOpen={opts.nav?.openDataset}
        canOpen={opts.nav === undefined ? undefined : (id) => index.has(id)}
        page={fit.page}
        pages={fit.pages}
        onPages={fit.onPages}
      />
    ),
    caption: opts.page
      ? `Each dot is one dataset and the set covering machine. Across is the report's figure with whole lineages held out. Up is the same model's figure on the new genomes, and the bar through the dot is its ${level} interval. A dot under the line scored lower on the new genomes than its report says. A figure reads below, and its dot is hollow, when its whole interval is under the line. A dataset holds when neither its sensitivity nor its specificity reads below. Retrospective test within BV-BRC, not external validation.`
      : `One dot per dataset. A retrospective test on newly deposited studies from the same database, not external validation and not an untouched held-out set. The two groups are scored apart; setting them side by side, and counting a dataset as holding, were added after the results were read.`,
    notesFold: opts.page
      ? {
          label: "Study details and all learner counts",
          body: (
            <div className="prose-measure space-y-2 text-note text-ink">
              <p>
                This is a retrospective test on newly deposited studies from the same database. The batch&apos;s details and label totals were read before the rules were frozen, so it is
                not an untouched held-out set. It is not external validation.
              </p>
              <p>
                The first group has {int(primary.frozen)} genomes on {plural(primary.datasets, "dataset")} in {plural(primary.species, "species", "species")}, and {int(primary.holds.scm.read)} of the
                datasets have a report figure to read. The second has {int(same.frozen)} genomes on {plural(same.datasets, "dataset")} in {plural(same.species, "species", "species")}, and{" "}
                {int(same.scored)} of its genomes were scored. The two groups cover different species and datasets. The plan scores them apart, and they were set side by side only after both
                results were read, so the page sets them side by side only to show each one, and draws no comparison between them. The plan reads sensitivity and specificity one at a
                time. Counting a dataset as holding when neither reads below was added after the results were read.
              </p>
              <p>
                The figures move both ways. For the set covering machine on the first group, sensitivity reads above the report on {int(c.sensitivityAbove)} of the {int(primary.holds.scm.read)}{" "}
                datasets and below it on {int(c.sensitivityBelow)}. Specificity reads below on {int(c.specificityBelow)} datasets and above on {int(c.specificityAbove)}. Only specificity reads
                below on {int(c.onlySpecificity)} datasets, only sensitivity on {int(c.onlySensitivity)}, and both on {int(c.both)}.
              </p>
              <p>
                One study holds at least half of the resistant genomes on {int(primary.oneStudyHalf)} of the {int(primary.withEstimates)} datasets in the first group. A sensitivity estimate on
                such a dataset is mostly that study&apos;s. The second group&apos;s batches are smaller, a median of {int(same.medianScored)} genomes scored on a dataset against{" "}
                {int(primary.medianScored)} in the first, so its intervals are wider and read below less often. On {same.oneStudyAll === same.withEstimates ? "each" : int(same.oneStudyAll)} of
                its {int(same.withEstimates)} datasets one study holds at least {pct(ONE_STUDY_ALL)} of the resistant genomes, so its result is mostly that of{" "}
                {plural(same.oneStudyAllStudies, "study", "studies")}.
              </p>
              <OutsideTable summaries={[primary, same]} />
              <p className="type-note">
                A learner&apos;s report figure is its figure with whole lineages held out. The known-gene rule has no training, so its report figure is the fixed rule on the whole cohort.
                Every report figure here, the lasso&apos;s included, is from the revision {rev} reports, the ones the test was frozen against. On {int(primary.ruleHoldsAtEdge)} of the {int(primary.holds.known_gene.holds)} datasets where the known-gene rule holds in the first
                group, its report figure is exactly 0% or 100%, and such a figure can be read one way only.
              </p>
              <p>
                The test shows that a figure moved. It does not say why, and it names no gene as a cause. It makes no claim that a model works, or fails, in a clinical lab.
              </p>
            </div>
          ),
        }
      : undefined,
    span: "wide",
    continues: true,
  };
};

// ---- input settings against the default -----------------------------------------------

/** Each changed input in a reader's words, keyed by the reading's own id,
 *  which never reaches the page. The default: at most 2,000 genomes per
 *  species by the label-weighted ranking, 31-letter k-mers only, 4,000
 *  screened features per fit (docs/input-configuration.md). */
const INPUT_WORDS: Record<string, string> = {
  "cap-1000": "At most 1,000 genomes per species",
  "cap-4000": "At most 4,000 genomes per species",
  "grr-v1": "Genomes picked across sequence types",
  k21: "21-letter k-mers",
  k25: "25-letter k-mers",
  "k-c": "Adding resistance-region probes",
  "k-h": "Adding simulated PCR-panel calls",
  "k-p": "Adding known-gene presence",
  "k-c-h-p": "Adding all three",
  "budget-1000": "1,000 screened features",
  "budget-16000": "16,000 screened features",
  "sentinel-seed-twin": "The default again, new learner seed",
  "sentinel-tuning-twin": "The default again, tuning folds drawn again",
};

const inputWords = (a: InputArm): string => {
  const w = INPUT_WORDS[a.id];
  if (w === undefined) throw new Error(`no reader's words for ${a.id}`);
  return w;
};

/** A learner's short name inside the input notes, as the notes name them. */
const LEARNER_SHORT: Record<InputLearner, string> = { scm: "set covering machine", cart: "decision tree", rf: "random forest", gbt: "boosted trees", lasso: "lasso" };

/** The count of changed settings opening a sentence: up to twelve in words. */
const settingsWord = (n: number): string => [...WORDS, "Eleven", "Twelve"][n] ?? int(n);

/** "(sign p 0.0293)", or nothing for a row with no non-zero change to test. */
export const signP = (r: LearnerCounts): string => (r.p === null ? "" : ` (sign p ${r.p.toFixed(4)})`);

const CHANGED_TITLE = "Each input changed once";
const TWIN_TITLE = "The default run again, no input changed";

const inputGroups = (): InputGroup[] => {
  const s = inputSummary();
  const rows = (arms: readonly InputArm[]) =>
    arms.map((a) => ({ key: a.id, name: inputWords(a), better: a.all.better, worse: a.all.worse, datasets: a.all.datasets, p: a.all.p, median: a.all.median }));
  return [
    { title: CHANGED_TITLE, rows: rows(s.changed) },
    { title: TWIN_TITLE, rows: rows(s.twins) },
  ];
};

/** Datasets better, then worse, per species: the reading's table by species. */
const InputSpeciesTable = () => {
  const s = inputSummary();
  const cell = (c: { better: number; worse: number; datasets: number }) => (c.datasets === 0 ? "none compared" : `${int(c.better)}, ${int(c.worse)} of ${int(c.datasets)}`);
  const rows = (arms: readonly InputArm[]) => arms.map((a) => ({ key: a.id, name: inputWords(a), cells: [...a.species.map(cell), cell(a.all)] }));
  return (
    <NumberTable
      label="Datasets better, then worse, by species"
      head={["Change", ...INPUT_COMPARISON.species.map((x) => speciesName(x.name)), "All four"]}
      groups={[
        { title: CHANGED_TITLE, rows: rows(s.changed) },
        { title: TWIN_TITLE, rows: rows(s.twins) },
      ]}
    />
  );
};

/** Two shares of the summed calls, under the default and under the change. */
const shareMove = ([was, now]: readonly number[]): string => `${pct(was)} → ${pct(now)}`;

/** The reading by learner with whole lineages held out: one group per change,
 *  in the order of the main rows, five learners each, with the datasets worse
 *  and better and the shares of resistant and susceptible genomes called
 *  right, from the summed calls. Under LEARNER_WIDE, measured on its own
 *  frame, the datasets compared and the susceptible share leave the row, so
 *  it reads without scrolling and a screen reader meets the same columns. */
const LEARNER_WIDE = 600;

const InputLearnerTable = () => {
  const s = inputSummary();
  const frame = useRef<HTMLDivElement | null>(null);
  const wide = useWidth(frame) >= LEARNER_WIDE;
  const head: readonly { text: string; wide?: boolean }[] = [
    { text: "Learner" },
    { text: "Worse" },
    { text: "Better" },
    { text: "Of", wide: true },
    { text: "Resistant found, default → change" },
    { text: "Susceptible called susceptible, default → change", wide: true },
  ];
  const cols = head.filter((h) => wide || h.wide !== true);
  const table = (
    <table className={`w-full border-collapse text-control ${wide ? "min-w-[40rem]" : ""}`}>
      <thead>
        <tr className="border-b border-hair">
          {cols.map((h, i) => (
            <th key={h.text} scope="col" className={`${TH} ${i === 0 ? "text-left" : "text-right"}`}>
              {h.text}
            </th>
          ))}
        </tr>
      </thead>
      {[...s.changed, ...s.twins].map((a) => (
        <tbody key={a.id} data-learner-group={inputWords(a)}>
          <tr className="border-b border-hair">
            <th scope="rowgroup" colSpan={cols.length} className="px-2 pb-1.5 pt-4 text-left text-tiny font-medium text-muted-text">
              {inputWords(a)}
            </th>
          </tr>
          {INPUT_LEARNERS.map((l) => {
            const r = a.learners[l];
            return (
              <tr key={l} data-learner={l} className="border-b border-hair">
                <th scope="row" className="px-2 py-1 text-left font-normal">
                  {LEARNER_NAME[l]}
                </th>
                <td className="px-2 py-1 text-right tabular-nums">{int(r.worse)}</td>
                <td className="px-2 py-1 text-right tabular-nums">{int(r.better)}</td>
                {wide ? <td className="px-2 py-1 text-right tabular-nums">{int(r.datasets)}</td> : null}
                <td className="whitespace-nowrap px-2 py-1 text-right tabular-nums">{shareMove(r.recall)}</td>
                {wide ? <td className="whitespace-nowrap px-2 py-1 text-right tabular-nums">{shareMove(r.specificity)}</td> : null}
              </tr>
            );
          })}
        </tbody>
      ))}
    </table>
  );
  return (
    <div ref={frame} className="max-w-[48rem]">
      <ScrollFrame label="Each change by learner, whole lineages held out">{table}</ScrollFrame>
      <p className="prose-measure mt-2 text-muted-text">
        Worse and better count the datasets where the change&apos;s log loss for that learner was higher or lower than the default&apos;s. The shares come from the calls summed over
        the datasets, with a genome counted once per repeat. This reading was designed after the results had been read, and it decides nothing.
      </p>
    </div>
  );
};

export const inputsFinding = (_m: Manifest, opts: FindingOptions): Finding => {
  const c = INPUT_COMPARISON;
  const s = inputSummary();
  const cap1000 = armById("cap-1000").all;
  const budget1000 = armById("budget-1000").all;
  const cap4000 = armById("cap-4000");
  const salmonella = cap4000.species[speciesIndex("Salmonella enterica")]!;
  const told = prediction("cap-4000");
  const unseen = listWords(c.predictions.species.map(speciesName));
  const moved = (id: string) => {
    const k = armById(id).contrasts;
    return `${int(k.beyond)} of ${int(k.made)}`;
  };
  // The two species the document names as too small to decide anything alone.
  const small = ["Neisseria gonorrhoeae", "Staphylococcus aureus"].map((n) => c.species[speciesIndex(n)]!);
  const p4 = (v: number) => v.toFixed(4);
  // The reading by learner, whole lineages held out.
  const byLearner = cap4000.learners;
  const others = signPRange(INPUT_LEARNERS.filter((l) => l !== "scm").map((l) => byLearner[l]));
  const clofazimine = namedRow("mycobacterium_tuberculosis__clofazimine", "cap-4000", "scm");
  const fewer = armById("cap-1000").learners;
  const screen = armById("budget-1000").learners;
  const screened = ["rf", "gbt", "lasso"] as const;
  const untuned = untunedLearners();
  // The median change of the two smaller settings, against the plan's margin.
  const margin = (median: number) => (Math.abs(median) >= c.margin ? "more than" : "less than");
  return {
    id: "inputs",
    title: "Input settings",
    result: opts.page
      ? `${settingsWord(s.changed.length)} input settings were each changed once and scored against the default on ${plural(s.species, "species", "species")}, by log loss with whole lineages held out. By the plan's tests, no change beat the default across the ${int(s.species)} species. At most 1,000 genomes per species scored worse on ${int(cap1000.worse)} of ${int(cap1000.datasets)} datasets, by a median of ${p4(Math.abs(cap1000.median))} in log loss, ${margin(cap1000.median)} the plan's ${c.margin} margin; 1,000 screened features scored worse on ${int(budget1000.worse)} of ${int(budget1000.datasets)}, by a median of ${p4(Math.abs(budget1000.median))}, ${margin(budget1000.median)} the margin.`
      : `By the plan's tests, no changed input beat the default across ${plural(s.species, "species", "species")}.`,
    figure: (fit: PagedFit) => (
      <InputRows
        label="Each changed input against the default: datasets worse and better"
        groups={inputGroups()}
        slide={!opts.page}
        height={fit.height}
        page={fit.page}
        pages={fit.pages}
        onPages={fit.onPages}
      />
    ),
    caption: opts.page
      ? "Each row is one changed input. Worse and better count the datasets where the change's log loss, averaged over the learners, was higher or lower than the default's, with whole lineages held out. Sign p is a two-sided exact sign test over those datasets; a species' datasets share genomes, so it guides and does not decide. The last two rows run the default again with no input changed, so they show how far a score moves by chance."
      : `Datasets where each change scored worse and better than the default, by log loss with whole lineages held out. Each dataset's change is averaged over the five learners; the page gives them by learner, with the resistant genomes found. Sign p guides and does not decide. The last two rows run the default again. ${plural(s.species, "species", "species")}, ${int(s.answered)} datasets with a result.`,
    notesFold: opts.page
      ? {
          label: "Detailed reading and caveats",
          body: (
            <div className="prose-measure space-y-2 text-note text-ink">
              <p>
                The default is at most 2,000 genomes per species, picked by a ranking on their drug labels; 31-letter k-mers and nothing else; and 4,000 screened features per fit for the random
                forest, the boosted trees and the lasso. The pipeline already tunes {spelledLower(INPUT_LEARNERS.length - untuned.length)} of the {spelledLower(INPUT_LEARNERS.length)} learners inside each training fold (
                {listWords(untuned.map((l) => `the ${LEARNER_SHORT[l]}`))} {untuned.length === 1 ? "runs" : "run"} with set parameters), and the second repeat run draws those tuning folds again. The{" "}
                {int(s.species)} species are {listWords(c.species.map((x) => x.name))}. They have {plural(s.datasets, "dataset")}, and {int(s.answered)} have a result with whole lineages held
                out: {listWords(c.species.map((x) => `${speciesName(x.name)} ${int(x.answered)} of ${int(x.datasets)}`))}.
              </p>
              <p>
                At most 4,000 genomes per species scored better on {int(cap4000.all.better)} of {int(cap4000.all.datasets)} datasets (sign p {p4(cap4000.all.p)}), and {int(salmonella.better)} of
                the {int(cap4000.all.better)} are Salmonella&apos;s: it scored better on {int(salmonella.better)} of {int(salmonella.datasets)} Salmonella datasets. The plan predicted
                it would score better on the two species it had not yet seen, {unseen}. There it scored better on {int(told.better)} of {int(told.of)} datasets, which a sign test can&apos;t tell from an even split, so the prediction failed.
              </p>
              <p>
                Log loss scores the probabilities a learner gives. It can improve while the learner finds fewer resistant genomes, and the five learners&apos; log loss is not on one scale: the
                set covering machine answers yes or no, and it carries {pct(byLearner.scm.share.units, 0)} of the five learners&apos; summed change for 4,000 genomes. By learner, 4,000 genomes
                scored better on {int(byLearner.scm.better)} of {int(byLearner.scm.datasets)} datasets for the set covering machine{signP(byLearner.scm)} and showed no direction for the
                other four{others === null ? "" : ` (sign p ${p4(others[0])} to ${p4(others[1])})`}. On TB clofazimine, 4,000 genomes improved the set covering machine&apos;s log loss while
                its correct resistant calls fell from {int(clofazimine.default.tp)} to {int(clofazimine.arm_calls.tp)} of {int(clofazimine.default.tp + clofazimine.default.fn)} (calls summed
                over {spelledLower(clofazimine.repeats)} repeats, so each genome counts {spelledLower(clofazimine.repeats)} times). 1,000 genomes scored worse on more datasets than better for
                every learner, of {int(fewer.scm.datasets)}: {listWords(INPUT_LEARNERS.map((l) => `${LEARNER_SHORT[l]} ${int(fewer[l].worse)}`))}. 1,000 screened features cannot move the set
                covering machine or the decision tree, which do not use the screen; for the other three it scored worse on {int(screen[screened[0]].worse)} of {int(screen.rf.datasets)}{" "}
                datasets ({LEARNER_SHORT[screened[0]]}), {listWords(screened.slice(1).map((l) => `${int(screen[l].worse)} (${LEARNER_SHORT[l]})`))}.
                The reading by learner was designed after the results had been read, and it decides nothing.
              </p>
              <p>
                A count with no direction doesn&apos;t show that a change equals the default. 21-letter k-mers moved {moved("k21")} comparisons of one dataset and one learner by {c.margin} or
                more in log loss, either way; 25-letter k-mers moved {moved("k25")}, and genomes picked across sequence types {moved("grr-v1")}. The default run again with its tuning folds
                drawn again moved {moved("sentinel-tuning-twin")}.
              </p>
              <p>
                Of {int(s.tested)} comparisons of one dataset and one learner that were tested, {int(s.firm)} were decided the same way inside their species and across the{" "}
                {int(s.species)} species together: {int(s.firmBetter)} better and {int(s.firmWorse)} worse, {int(s.firmForest)} of them on the random forest.
              </p>
              <p>
                {speciesName(small[0]!.name)} has {plural(small[0]!.answered, "dataset")} with a result and {speciesName(small[1]!.name)} {int(small[1]!.answered)}, too few to decide anything
                alone. The plan for this reading was fixed after partial Salmonella and Gonorrhea results had been seen and before the other two species finished, and no public timestamp attests
                it.
              </p>
              <p>
                The score is log loss with whole lineages held out. The test does not show that the default is the best setting, or that the inputs do not matter: by the plan&apos;s tests, no
                single change beat it across these {int(s.species)} species.
              </p>
            </div>
          ),
        }
      : undefined,
    span: "wide",
    continues: true,
    more: opts.page
      ? [
          { label: "Each change by species", body: <InputSpeciesTable /> },
          { label: "Each change by learner", body: <InputLearnerTable /> },
        ]
      : undefined,
  };
};

// ---- holding out whole studies (BioProjects) -------------------------------------------

const signedDec = (v: number, digits = 3): string => `${v < 0 ? "−" : "+"}${Math.abs(v).toFixed(digits)}`;

const contrastCell = (c: StudyContrast, asPoints = false): string => {
  const val = asPoints ? signedPoints(c.median) : signedDec(c.median, 3);
  return `${val} (${c.reading})`;
};

const StudySplitTable = ({ page }: { page: boolean }) => (
  <NumberTable
    label="Study folds minus random folds, first experiment"
    head={page ? ["Learner", "Recall, points", "Specificity, points", "Log loss", "Plan reading"] : ["Learner", "Recall, points", "Specificity, points", "Log loss"]}
    groups={[
      {
        rows: STUDY_LEARNERS.map((l) => {
          const r = STUDY_SPLIT.first[l];
          const base = [contrastCell(r.recall, true), contrastCell(r.specificity, true), contrastCell(r.log_loss, false)];
          return { key: l, name: LEARNER_NAME[l], cells: page ? [...base, r.rule === "cost" ? `cost (${r.keep} of 9 species leave-outs)` : r.rule] : base };
        }),
      },
    ]}
    slide={!page}
  />
);

const StudySplitRepeatedTable = () => (
  <>
    <NumberTable
      label="Second experiment across repeated fold draws"
      head={["Learner", "Contrast", "Recall, points", "Specificity, points", "Loss", "Draw pairs showing cost"]}
      groups={[
        {
          rows: STUDY_LEARNERS.flatMap((l) =>
            (
              [
                ["SR", "Study − random"],
                ["SM", "Study − matched"],
                ["MR", "Matched − random"],
              ] as const
            ).map(([fam, label]) => {
              const e = STUDY_SPLIT.second[l][fam];
              return {
                key: `${l}-${fam}`,
                name: `${LEARNER_NAME[l]}`,
                cells: [label, contrastCell(e.recall, true), contrastCell(e.specificity, true), contrastCell(e.loss, false), `${e.cost} of ${e.pairs} (${e.answer})`],
              };
            }),
          ),
        },
      ]}
    />
    <p className="type-note mt-2">
      Loss is the error rate for the set covering machine and log loss for the other four learners. Matched random folds copy each study draw&apos;s fold sizes and resistant counts.
    </p>
  </>
);

const StudyVsLineageTable = () => (
  <>
    <NumberTable
      label="Study folds minus lineage split"
      head={["Learner", "Recall, points", "Specificity, points", "Log loss"]}
      groups={[
        {
          rows: STUDY_LEARNERS.map((l) => {
            const e = STUDY_SPLIT.vs_lineage[l];
            return {
              key: l,
              name: LEARNER_NAME[l],
              cells: [contrastCell(e.recall, true), contrastCell(e.specificity, true), contrastCell(e.log_loss, false)],
            };
          }),
        },
      ]}
    />
    <p className="type-note mt-2">
      Over the {int(STUDY_SPLIT.lineage_datasets)} datasets that have a lineage split, study minus lineage is not shown on log loss for 4 of 5 learners; the first plan gave these contrasts no rule.
    </p>
  </>
);

export const studySplitFinding = (_m: Manifest, opts: FindingOptions): Finding => {
  const s = studySplitSummary();
  return {
    id: "study-split",
    title: "Study splits",
    result: opts.page
      ? `In a retrospective split by study inside one database, BV-BRC (${int(s.datasets)} datasets, ${int(s.species)} species, ${int(s.pairs)} genome-drug pairs), folds that keep each BioProject whole score worse than random folds on the same genomes. Log loss and specificity read worse for ${int(s.logLossWorse)} of 5 learners; recall reads worse for the random forest and boosted trees, and is lower but not shown for the set covering machine, decision tree and lasso.`
      : `In BV-BRC (${int(s.datasets)} datasets, ${int(s.species)} species), folds holding whole BioProjects out score worse than random folds on log loss and specificity for ${int(s.logLossWorse)} of 5 learners.`,
    figure: <StudySplitTable page={opts.page} />,
    caption: opts.page
      ? "Each cell is the median paired difference (study folds minus random folds) over 70 datasets, with its reading against an exact 95% species bootstrap interval over 9 species. A BioProject stands in for a study. This is a retrospective split by study inside one database and never external validation."
      : "Median paired difference (study minus random) over 70 datasets in 9 species, read against exact 95% species intervals. Retrospective split inside BV-BRC, never external validation.",
    notesFold: opts.page
      ? {
          label: "Repeated draw and lineage-overlap notes",
          body: (
            <div className="prose-measure space-y-1.5 text-note text-ink">
              <p>
                Across five repeated study assignments and five random draws (25 study-random draw pairs), every learner shows a cost in 25 of 25 study-random draw pairs and in 5 of 5 study-matched draw pairs (matched folds copy each study fold&apos;s size and resistant count).
              </p>
              <p>
                The design does not separate study from lineage: study folds keep every study mate out of training and roughly half of lineage-cluster mates as well. Of the {int(s.pairs)} pairs, {int(STUDY_SPLIT.no_study_pairs)} have no BioProject.
              </p>
            </div>
          ),
        }
      : undefined,
    span: "unit",
    more: opts.page
      ? [
          { label: "Repeated draws and matched fold shapes", body: <StudySplitRepeatedTable /> },
          { label: "Compared with the lineage split", body: <StudyVsLineageTable /> },
        ]
      : undefined,
  };
};

// ---- another public database (NCBI Pathogen Detection) ---------------------------------

const OtherDatabaseSummaryTable = ({ page }: { page: boolean }) => {
  const s = otherDatabaseSummary();
  return (
    <NumberTable
      label="Released Revision 14 models on NCBI Pathogen Detection genomes"
      head={
        page
          ? ["Learner", "Species meeting plan (of 8)", "Datasets holding (8 species)", "Recall below", "Log loss worse", "E. coli pilot holding"]
          : ["Learner", "Species met (of 8)", "Datasets holding", "E. coli pilot"]
      }
      groups={[
        {
          rows: OTHER_DB_LEARNERS.map((l) => {
            const t = s.totals[l];
            const p = s.pilot[l];
            const sp = t.plan_not_assessable > 0 ? `${t.plan_meets} of ${t.assessable} assessable (${t.plan_not_assessable} n/a)` : `${t.plan_meets} of ${t.species}`;
            return {
              key: l,
              name: LEARNER_NAME[l],
              cells: page
                ? [sp, `${t.holds} of ${t.estimable}`, int(t.recall_below), int(t.log_loss_worse), `${p.holds} of ${p.estimable}`]
                : [sp, `${t.holds} of ${t.estimable}`, `${p.holds} of ${p.estimable}`],
            };
          }),
        },
      ]}
      slide={!page}
    />
  );
};

const OtherDatabaseSpeciesTable = () => {
  const bySp = new Map<string, Record<string, { holds: number; estimable: number; rule: string }>>();
  for (const r of OTHER_DATABASE.by_species) {
    const cur = bySp.get(r.species) ?? {};
    cur[r.learner] = { holds: r.holds, estimable: r.estimable, rule: r.rule };
    bySp.set(r.species, cur);
  }
  const fmt = (entry: { holds: number; estimable: number; rule: string } | undefined) =>
    entry === undefined || entry.estimable === 0 ? "n/a" : `${entry.holds} of ${entry.estimable} (${entry.rule})`;
  return (
    <>
      <NumberTable
        label="NCBI Pathogen Detection results by species and BioProject overlap"
        head={["Species", "Scored genomes", "Shared BioProject", "SCM", "Decision tree", "Lasso"]}
        groups={[
          {
            title: "Eight species (plan fixed before labels)",
            rows: OTHER_DATABASE.species
              .filter((s) => s.part === "eight")
              .map((s) => {
                const m = bySp.get(s.slug) ?? {};
                return {
                  key: s.slug,
                  name: s.name,
                  cells: [int(s.scored), `${int(s.shared_bioproject)} (${pct(s.shared_bioproject / s.scored)})`, fmt(m.scm), fmt(m.cart), fmt(m.lasso)],
                };
              }),
          },
          {
            title: "Pilot (exploratory)",
            rows: OTHER_DATABASE.species
              .filter((s) => s.part === "pilot")
              .map((s) => {
                const m = bySp.get(s.slug) ?? {};
                return {
                  key: s.slug,
                  name: s.name,
                  cells: [int(s.scored), `${int(s.shared_bioproject)} (${pct(s.shared_bioproject / s.scored)})`, fmt(m.scm), fmt(m.cart), fmt(m.lasso)],
                };
              }),
          },
        ]}
      />
      <p className="type-note mt-2">
        Shared BioProject counts scored genomes in a BioProject that also contains training genomes (a lower bound). Random forest and boosted trees were not scored because published reports hold feature importances only.
      </p>
    </>
  );
};

export const otherDatabaseFinding = (_m: Manifest, opts: FindingOptions): Finding => {
  const s = otherDatabaseSummary();
  const sEnterica = OTHER_DATABASE.species.find((sp) => sp.slug === "salmonella_enterica");
  const cColi = OTHER_DATABASE.species.find((sp) => sp.slug === "campylobacter_coli");
  return {
    id: "other-database",
    title: "NCBI database",
    result: opts.page
      ? `The released revision ${int(OTHER_DATABASE.evaluation_revision)} models were scored on ${int(s.totalGenomes)} NCBI Pathogen Detection genomes outside BV-BRC's labelled set by BioSample and assembly accession. This is a test on data from another public database that shares isolates with the training database and never external validation. Under the plan's rule, the set covering machine meets in ${int(s.totals.scm.plan_meets)} of ${int(s.eightSpecies)} species (${int(s.totals.scm.holds)} of ${int(s.totals.scm.estimable)} datasets; recall below in ${int(s.totals.scm.recall_below)}, log loss worse in ${int(s.totals.scm.log_loss_worse)}), the decision tree in ${int(s.totals.cart.plan_meets)} of ${int(s.eightSpecies)} (${int(s.totals.cart.holds)} of ${int(s.totals.cart.estimable)}), and the lasso in ${int(s.totals.lasso.plan_meets)} of the ${int(s.totals.lasso.assessable)} species where it can be read (${int(s.totals.lasso.holds)} of its ${int(s.totals.lasso.estimable)} datasets across the eight). In the E. coli pilot, SCM holds on ${int(s.pilot.scm.holds)} of ${int(s.pilot.scm.estimable)} datasets and the decision tree on ${int(s.pilot.cart.holds)} of ${int(s.pilot.cart.estimable)}.`
      : `On ${int(s.totalGenomes)} NCBI Pathogen Detection genomes (not external validation), SCM meets the plan's rule in ${int(s.totals.scm.plan_meets)} of ${int(s.eightSpecies)} species, CART in ${int(s.totals.cart.plan_meets)} of ${int(s.eightSpecies)}, and lasso in ${int(s.totals.lasso.plan_meets)} of ${int(s.totals.lasso.assessable)} species where it can be read.`,
    figure: opts.page ? (
      <div className="space-y-5">
        <WholePartsBar
          compact
          wholeLabel="Set covering machine across 8 planned species"
          total={s.eightSpecies}
          parts={[
            { key: "meets", label: "Meets plan rule", count: s.totals.scm.plan_meets, tone: "live" },
            { key: "misses", label: "Does not meet", count: s.eightSpecies - s.totals.scm.plan_meets, tone: "coral" },
          ]}
        />
        <OtherDatabaseSummaryTable page={opts.page} />
      </div>
    ) : (
      <OtherDatabaseSummaryTable page={opts.page} />
    ),
    caption: opts.page
      ? "A dataset holds under the plan's rule when recall is not below and log loss is not worse than the release's lineage split (by 95% intervals). A learner meets in a species when it holds on more than half of at least 3 estimable datasets. The rule reads recall and log loss only, so a dataset can hold while a learner calls every susceptible genome resistant."
      : "Test on data from another public database (NCBI Pathogen Detection), not external validation. The rule reads recall and log loss only and does not read specificity.",
    note: opts.page ? (
      <div className="prose-measure mt-3 space-y-1.5 text-note text-ink">
        <p>
          In <em>S. enterica</em> ({sEnterica ? `${int(sEnterica.shared_bioproject)} of ${int(sEnterica.scored)}` : "most"}) and <em>C. coli</em> (
          {cColi ? `${int(cColi.shared_bioproject)} of ${int(cColi.scored)}` : "most"}), most scored genomes come from a BioProject that also contains training genomes. Intervals
          over genomes treat related genomes as independent, and random forest and boosted trees were not scored.
        </p>
      </div>
    ) : undefined,
    span: "unit",
    more: opts.page ? { label: "By species and BioProject overlap", body: <OtherDatabaseSpeciesTable /> } : undefined,
  };
};

// ---- further stress tests and tool comparisons -----------------------------------------

const ComparisonsSummaryTable = ({ page }: { page: boolean }) => {
  const d = ADDITIONAL_STUDIES;
  const rows = [
    {
      key: "time-split",
      name: "First-public-day split",
      cells: page
        ? [
            `${int(d.time_split.datasets)} datasets (${int(d.time_split.species)} species)`,
            `Worse on log loss & BA for ${int(d.time_split.total_log_loss_worse)} of 5 learners; recall worse for ${int(d.time_split.total_recall_worse)} of 5`,
            "Retrospective split inside BV-BRC",
          ]
        : [
            `${int(d.time_split.datasets)} sets`,
            `Log loss & BA worse (${int(d.time_split.total_log_loss_worse)}/5)`,
            "BV-BRC dates only",
          ],
    },
    {
      key: "kover",
      name: "Kover 2.0.7 vs GRM SCM",
      cells: page
        ? [
            `${int(d.kover.datasets)} smallest datasets (${int(d.kover.genomes)} genomes)`,
            `Kover minus SCM: ${signedPoints(d.kover.balanced_accuracy.value)} pts BA as run (lower on ${int(d.kover.balanced_accuracy.lower)} of ${int(d.kover.datasets)})`,
            `Small datasets (<=150 genomes); gap turns on Kover's tie order (${signedDec(d.kover.balanced_accuracy.value, 3)} as run, ${signedDec(d.kover.ties_equal_ba.value, 3)} when each tied first rule counts equally)`,
          ]
        : [
            `${int(d.kover.datasets)} sets`,
            `Kover ${signedPoints(d.kover.balanced_accuracy.value)} pts BA`,
            "As run; tie order",
          ],
    },
    {
      key: "dense-network",
      name: "Dense neural network",
      cells: page
        ? [
            `${int(d.dense_network.datasets)} datasets (${int(d.dense_network.species)} species)`,
            `${signedPoints(d.dense_network.vs_best5.balanced_accuracy.diff)} pts vs hindsight best (${int(d.dense_network.vs_best5.balanced_accuracy.positive)} of ${int(d.dense_network.datasets)} higher); ${d.dense_network.outcome}`,
            "One setting on 4,000 screened features",
          ]
        : [
            `${int(d.dense_network.datasets)} sets`,
            `${signedPoints(d.dense_network.vs_best5.balanced_accuracy.diff)} pts; ${d.dense_network.outcome}`,
            "1 net, 4k screen",
          ],
    },
    {
      key: "amrfinderplus",
      name: "AMRFinderPlus 4.2.7 program",
      cells: page
        ? [
            `${int(d.amrfinderplus.datasets)} datasets (${int(d.amrfinderplus.species)} species)`,
            `Ahead of GRM rule on ${int(d.amrfinderplus.program_vs_known_gene_rule.ahead)} of ${int(d.amrfinderplus.datasets)} (${int(d.amrfinderplus.program_vs_known_gene_rule.ahead_by_10pts)} by >=10 pts, ${int(d.amrfinderplus.program_vs_known_gene_rule.ahead_by_10pts_quinolone)} quinolones); lineage learners span 0`,
            "Catalog may include these public isolates",
          ]
        : [
            `${int(d.amrfinderplus.datasets)} sets`,
            `Ahead of rule ${int(d.amrfinderplus.program_vs_known_gene_rule.ahead)}/${int(d.amrfinderplus.datasets)}; roughly ties learners`,
            "Catalog overlap possible",
          ],
    },
    {
      key: "tbprofiler",
      name: "TBProfiler 6.6.3 (M. tuberculosis)",
      cells: page
        ? [
            `${int(d.tbprofiler.by_name_endpoints)} named (${int(d.tbprofiler.graded_endpoints)} graded) TB reports`,
            `Higher BA than SCM on ${int(d.tbprofiler.graded_vs_learners_lineage.scm.tool_higher)}/${int(d.tbprofiler.graded_endpoints)}, CART ${int(d.tbprofiler.graded_vs_learners_lineage.cart.tool_higher)}, RF ${int(d.tbprofiler.graded_vs_learners_lineage.rf.tool_higher)}, GBT & lasso ${int(d.tbprofiler.graded_vs_learners_lineage.gbt.tool_higher)}`,
            `Assemblies not reads (${int(d.tbprofiler.by_name_rows_without_call)} no-calls)`,
          ]
        : [
            `${int(d.tbprofiler.graded_endpoints)} graded`,
            `Ahead of SCM ${int(d.tbprofiler.graded_vs_learners_lineage.scm.tool_higher)}/${int(d.tbprofiler.graded_endpoints)}, RF ${int(d.tbprofiler.graded_vs_learners_lineage.rf.tool_higher)}/${int(d.tbprofiler.graded_endpoints)}`,
            "Assemblies, not reads",
          ],
    },
  ];
  return (
    <NumberTable
      label="Further stress tests and external tool comparisons"
      head={["Study", "Scale", "Headline result", "Scope limit"]}
      groups={[{ rows }]}
      slide={!page}
    />
  );
};

const TimeAndDenseTable = () => {
  const d = ADDITIONAL_STUDIES;
  return (
    <>
      <NumberTable
        label="First-public-day split and dense neural network by learner"
        head={["Learner", "Time split recall, pts", "Time split log loss", "Dense net minus learner BA, pts", "Dense net minus learner recall, pts", "Dense net minus learner log loss"]}
        groups={[
          {
            rows: COMPARISON_LEARNERS.map((l) => {
              const t = d.time_split.by_learner[l];
              const n = d.dense_network.by_learner[l];
              return {
                key: l,
                name: LEARNER_NAME[l],
                cells: [
                  `${signedPoints(t.recall.median)} (${t.recall.reading})`,
                  `${signedDec(t.log_loss.median, 3)} (${t.log_loss.reading})`,
                  signedPoints(n.balanced_accuracy.diff),
                  signedPoints(n.recall.diff),
                  signedDec(n.log_loss.diff, 3),
                ],
              };
            }),
          },
        ]}
      />
      <p className="type-note mt-2">
        Time split shows past-only training minus a size-matched random draw on {int(d.time_split.datasets)} datasets ({int(d.time_split.tested_pairs)} tested pairs). Dense net
        shows the one-setting neural network minus each learner on lineage splits across {int(d.dense_network.datasets)} datasets ({int(d.dense_network.species)} species).
      </p>
    </>
  );
};

const ToolsByLearnerTable = () => {
  const d = ADDITIONAL_STUDIES;
  return (
    <>
      <NumberTable
        label="AMRFinderPlus 4.2.7 and TBProfiler 6.6.3 against each learner on lineage splits"
        head={["Learner", "Learner minus AMRFinderPlus BA, pts", "Learner minus AMRFinderPlus sens, pts", "Learner minus AMRFinderPlus spec, pts", "TBProfiler higher BA (of 14)", "Learner minus TBProfiler BA, pts"]}
        groups={[
          {
            rows: COMPARISON_LEARNERS.map((l) => {
              const a = d.amrfinderplus.by_learner_lineage[l];
              const t = d.tbprofiler.graded_vs_learners_lineage[l];
              return {
                key: l,
                name: LEARNER_NAME[l],
                cells: [
                  signedPoints(a.ba_median),
                  signedPoints(a.sens_median),
                  signedPoints(a.spec_median),
                  `${int(t.tool_higher)} of ${int(d.tbprofiler.graded_endpoints)}`,
                  signedPoints(t.median_learner_minus_tool),
                ],
              };
            }),
          },
        ]}
      />
      <p className="type-note mt-2">
        AMRFinderPlus 4.2.7 covers {int(d.amrfinderplus.datasets)} datasets across {int(d.amrfinderplus.species)} species; every learner&apos;s 95% species interval on balanced
        accuracy spans zero. TBProfiler 6.6.3 ran on 2,000 M. tuberculosis assemblies ({int(d.tbprofiler.graded_rows_with_call)} of {int(d.tbprofiler.graded_rows)} graded rows
        called; {int(d.tbprofiler.graded_rows_without_call)} no-calls). Both catalogues are newer than many of these public genomes, which can favour the catalogue tools.
      </p>
    </>
  );
};

export const comparisonsFinding = (_m: Manifest, opts: FindingOptions): Finding => {
  const d = ADDITIONAL_STUDIES;
  return {
    id: "comparisons",
    title: "Other comparisons",
    result: opts.page
      ? `Five additional revision ${int(d.evaluation_revision)} records test temporal generalization and compare GRM against outside tools and a neural network. Training only on earlier public dates scores worse than a random draw on log loss and balanced accuracy for ${int(d.time_split.total_log_loss_worse)} of 5 learners (recall worse for ${int(d.time_split.total_recall_worse)} of 5, ${int(d.time_split.datasets)} datasets). On lineage splits, GRM's set covering machine leads Kover 2.0.7 by ${points(Math.abs(d.kover.balanced_accuracy.value))} as run on ${int(d.kover.datasets)} small datasets, a dense neural network establishes no gain over the classical learners (${int(d.dense_network.datasets)} datasets), the full AMRFinderPlus 4.2.7 program beats GRM's simplified known-gene rule on ${int(d.amrfinderplus.program_vs_known_gene_rule.ahead)} of ${int(d.amrfinderplus.datasets)} datasets while roughly tying the 5 learners, and TBProfiler 6.6.3 scores higher than SCM on ${int(d.tbprofiler.graded_vs_learners_lineage.scm.tool_higher)} of ${int(d.tbprofiler.graded_endpoints)} graded M. tuberculosis drugs on assemblies.`
      : `Date splits score worse on log loss (${int(d.time_split.total_log_loss_worse)}/5), SCM leads Kover (${int(d.kover.datasets)} sets), dense net establishes no gain, AMRFinderPlus roughly ties learners, and TBProfiler leads SCM on ${int(d.tbprofiler.graded_vs_learners_lineage.scm.tool_higher)}/${int(d.tbprofiler.graded_endpoints)} graded TB drugs (assemblies).`,
    figure: <ComparisonsSummaryTable page={opts.page} />,
    caption: opts.page
      ? "Every row summarizes one committed revision 14 record. All five are retrospective comparisons on public genomes, not prospective or external validation. Catalogue tools (AMRFinderPlus and TBProfiler) use databases curated from public isolates and may overlap these cohorts; TBProfiler was run on assemblies rather than sequencing reads."
      : "Five committed revision 14 records on public genomes (retrospective, not external validation). Catalogue tools may overlap these public isolates; TBProfiler ran on assemblies.",
    span: "unit",
    more: opts.page
      ? [
          { label: "Time split and dense network by learner", body: <TimeAndDenseTable /> },
          { label: "AMRFinderPlus and TBProfiler by learner", body: <ToolsByLearnerTable /> },
        ]
      : undefined,
  };
};

export const FINDINGS = [
  corpusFinding,
  lineageFinding,
  learnersFinding,
  barsFinding,
  catalogFinding,
  panelsFinding,
  micFinding,
  outsideFinding,
  studySplitFinding,
  otherDatabaseFinding,
  comparisonsFinding,
  inputsFinding,
] as const;
