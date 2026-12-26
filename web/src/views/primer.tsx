// The primer: five short steps a reader with no genomics or statistics
// background needs before the findings. What a dataset is, what a genome
// feature is, what the two test splits mean, how to read one result and its
// errors, and what the numbers can and cannot support. One real report
// runs through the steps; its numbers come from the manifest at render time,
// and the two drawings that are not data say so. Overview shows the steps
// as one section above the findings; Present shows one step per slide.

import { useId, useState, type ReactNode } from "react";
import { Check, ChevronDown, X } from "lucide-react";
import type { CatalogRow, LearnerLite, Manifest } from "../data/schema";
import { datasetTitle, int, pct } from "../data/format";
import { BARS, barLabel } from "../data/metrics";
import { routeHref, type Navigator } from "../app/router";
import { FOCUS_RING } from "../ui/primitives";
import { AUDIT_SCOPE } from "../ui/EvaluationNotice";
import { MicPlateStrip } from "../charts/amr";
import { inApp, LINK, showSection } from "./findings";

/** The report the primer reads from: the best random-split learner's scores
 *  on both splits, with every rate the steps print. */
export interface PrimerExample {
  row: CatalogRow;
  random: LearnerLite & { balanced_accuracy: number };
  lineage: LearnerLite & { balanced_accuracy: number; sensitivity: number; specificity: number };
}

/** The dataset the brief's walkthroughs used when this report has it. */
const PREFERRED = ["escherichia_coli__ceftriaxone", "staphylococcus_aureus__clindamycin"];

const usable = (row: CatalogRow): PrimerExample | null => {
  const best = row.learners.find((l) => l.learner === row.best_learner);
  const random = best?.random;
  const lineage = best?.lineage;
  if (random == null || lineage == null || random.balanced_accuracy === null) return null;
  if (lineage.balanced_accuracy === null || lineage.sensitivity === null || lineage.specificity === null) return null;
  return { row, random: { ...random, balanced_accuracy: random.balanced_accuracy }, lineage: { ...lineage, balanced_accuracy: lineage.balanced_accuracy, sensitivity: lineage.sensitivity, specificity: lineage.specificity } };
};

/** A preferred dataset when it has both splits, else the largest that does;
 *  null when no report has a lineage-held-out result. */
export const primerExample = (m: Manifest): PrimerExample | null => {
  for (const id of PREFERRED) {
    const row = m.datasets.find((d) => d.id === id);
    const ex = row === undefined ? null : usable(row);
    if (ex !== null) return ex;
  }
  return (
    [...m.datasets]
      .sort((a, b) => b.n - a.n || a.id.localeCompare(b.id))
      .map(usable)
      .find((e): e is PrimerExample => e !== null) ?? null
  );
};

/** The lineage split's very major errors as one sentence: which learner,
 *  which drug and species, and that resistant genomes were called
 *  susceptible. */
export const missedSentence = (ex: PrimerExample): string =>
  `With lineages held out, the best learner for ${datasetTitle(ex.row)} called ${perHundred(ex).missed} of every 100 resistant genomes susceptible.`;

/** Per 100, rounded: how many resistant genomes were called susceptible and
 *  how many susceptible genomes were called resistant, on the lineage split. */
export const perHundred = (ex: PrimerExample): { missed: number; caught: number; flagged: number; cleared: number } => {
  const missed = Math.round((1 - ex.lineage.sensitivity) * 100);
  const flagged = Math.round((1 - ex.lineage.specificity) * 100);
  return { missed, caught: 100 - missed, flagged, cleared: 100 - flagged };
};

export interface PrimerStep {
  id: string;
  title: string;
  /** A slide's one-sentence headline. */
  lead: string;
  /** The page's fuller text: a few short sentences. */
  body: ReactNode;
  figure: ReactNode;
  /** What the figure shows, in a sentence or two. */
  caption: string;
}

// ---- figures ------------------------------------------------------------------

const FIG_LABEL = "text-control text-ink";
const FIG_NOTE = "text-control text-muted-text";

/** The example's genomes as one bar: resistant, then susceptible, each
 *  segment named with its count beneath, so colour is never the only cue. */
const CompositionFigure = ({ row }: { row: CatalogRow }) => {
  const s = row.n - row.n_resistant;
  const r = row.n === 0 ? 0 : row.n_resistant / row.n;
  return (
    <figure data-primer-figure="dataset" className="m-0 w-full max-w-[26rem]">
      <p className={FIG_NOTE}>{datasetTitle(row)}</p>
      <div className="mt-1.5 flex h-4 w-full gap-0.5" aria-hidden="true">
        <span className="h-full rounded-l-sm" style={{ width: `${r * 100}%`, background: "var(--series-r)" }} />
        <span className="h-full rounded-r-sm" style={{ width: `${(1 - r) * 100}%`, background: "var(--series-s)" }} />
      </div>
      <figcaption className="mt-1.5 flex justify-between gap-4">
        <span className={FIG_LABEL}>
          <span className="font-semibold tabular-nums">{int(row.n_resistant)}</span> resistant (R)
        </span>
        <span className={`${FIG_LABEL} text-right`}>
          <span className="font-semibold tabular-nums">{int(s)}</span> susceptible (S)
        </span>
      </figcaption>
    </figure>
  );
};

/** A drawing, not data: one 31-letter piece read from a stretch of DNA, and
 *  a yes-or-no table where each column is one feature. */
const SEQ = "TTGACCGATGCTGACGGCAGCGGTCAGCTGGATCGCTTAGCCAT";
const K_START = 6;
const K = 31;
const TABLE: { genome: string; call: "R" | "S"; has: [boolean, boolean, boolean] }[] = [
  { genome: "Genome 1", call: "R", has: [true, true, false] },
  { genome: "Genome 2", call: "R", has: [true, false, true] },
  { genome: "Genome 3", call: "S", has: [false, true, true] },
  { genome: "Genome 4", call: "S", has: [false, false, true] },
];

const FeatureFigure = () => (
  <figure data-primer-figure="feature" className="m-0 w-full max-w-[26rem]">
    <p className={FIG_NOTE}>Drawing, not data</p>
    <p className="mt-1.5 overflow-hidden whitespace-nowrap font-mono text-control tracking-normal text-muted-text" aria-hidden="true">
      {SEQ.slice(0, K_START)}
      <span className="rounded-sm bg-blue/[0.12] text-ink underline decoration-blue decoration-2 underline-offset-[3px]">{SEQ.slice(K_START, K_START + K)}</span>
      {SEQ.slice(K_START + K)}
    </p>
    <p className={`mt-1 ${FIG_NOTE}`}>One 31-letter piece (k-mer), underlined</p>
    <table className="mt-3 border-collapse text-control">
      <thead>
        <tr>
          <th scope="col" className="pr-4 text-left font-medium text-muted-text">
            <span className="sr-only">Genome</span>
          </th>
          {["Feature A", "B", "C"].map((h) => (
            <th key={h} scope="col" className="px-2 text-center font-medium text-muted-text">
              {h}
            </th>
          ))}
          <th scope="col" className="pl-4 text-left font-medium text-muted-text">
            Lab call
          </th>
        </tr>
      </thead>
      <tbody>
        {TABLE.map((t) => (
          <tr key={t.genome} className="border-t border-hair">
            <th scope="row" className="py-0.5 pr-4 text-left font-normal text-ink">
              {t.genome}
            </th>
            {t.has.map((h, i) => (
              <td key={i} className={`px-2 py-0.5 text-center ${h ? "font-semibold text-ink" : "text-muted-text"}`}>
                {h ? "yes" : "no"}
              </td>
            ))}
            <td className="py-0.5 pl-4 font-medium text-ink">{t.call}</td>
          </tr>
        ))}
      </tbody>
    </table>
  </figure>
);

/** A drawing of the two splits: five lineages of related genomes; filled
 *  squares are hidden from training. Random hides a scattered fifth, the
 *  lineage split one whole lineage. The example's scores sit beside each. */
const LINEAGES = [6, 4, 5, 3, 4];
const RANDOM_HIDDEN = new Set([2, 7, 12, 17, 20]);
const LINEAGE_HIDDEN = 2;

/** One split: its name and score on one line, then the lineages as one row
 *  of groups on fixed tracks, so both rows line up group for group at any
 *  width that holds them (about 290px); narrower, whole groups wrap. */
const SplitRow = ({ label, hidden, score }: { label: string; hidden: (lineage: number, index: number) => boolean; score?: string }) => {
  let index = 0;
  return (
    <div data-split-row="">
      <div className="flex items-baseline justify-between gap-x-4">
        <p className={FIG_LABEL}>{label}</p>
        {score === undefined ? null : <span className="text-headline font-semibold tabular-nums text-ink">{score}</span>}
      </div>
      <div className="mt-1 flex flex-wrap gap-x-2 gap-y-1" aria-hidden="true">
        {LINEAGES.map((size, l) => (
          <span key={l} data-lineage-group="" className="flex gap-0.5 border-b border-hair pb-1">
            {Array.from({ length: size }, () => {
              const i = index++;
              const h = hidden(l, i);
              return <span key={i} data-hidden={h ? "" : undefined} className={`block size-2.5 rounded-[2px] ${h ? "bg-ink" : "border border-ink/40"}`} />;
            })}
          </span>
        ))}
      </div>
    </div>
  );
};

const SplitFigure = ({ ex }: { ex: PrimerExample | null }) => (
  <figure data-primer-figure="splits" className="m-0 w-full max-w-[20rem] space-y-3">
    <SplitRow label="Random split" hidden={(_l, i) => RANDOM_HIDDEN.has(i)} score={ex === null ? undefined : pct(ex.random.balanced_accuracy)} />
    <SplitRow label="Lineages held out" hidden={(l) => l === LINEAGE_HIDDEN} score={ex === null ? undefined : pct(ex.lineage.balanced_accuracy)} />
    <figcaption className={`flex flex-wrap gap-x-4 gap-y-1 ${FIG_NOTE}`}>
      <span className="inline-flex items-center gap-1.5">
        <span aria-hidden="true" data-hidden-swatch="" className="block size-2.5 rounded-[2px] bg-ink" /> Hidden from training
      </span>
      <span className="inline-flex items-center gap-1.5">
        <span aria-hidden="true" className="block size-2.5 rounded-[2px] border border-ink/40" /> Trained on
      </span>
      <span>Groups are lineages{ex === null ? "" : `; scores are from ${datasetTitle(ex.row)}`}</span>
    </figcaption>
  </figure>
);

/** 100 genomes as a 10 by 10 grid; the errors are filled and come first, so
 *  their count reads by fill and position as well as colour. A filled square
 *  wears the colour of the call it got, as in the dataset bar. */
const Hundred = ({ errors, label, words, color }: { errors: number; label: string; words: string; color: string }) => (
  <div className="min-w-0">
    <p className={FIG_LABEL}>{label}</p>
    <div className="mt-1.5 grid w-max grid-cols-10 gap-[3px]" aria-hidden="true">
      {Array.from({ length: 100 }, (_, i) => (
        <span
          key={i}
          data-error={i < errors ? "" : undefined}
          className={`block size-[9px] rounded-[2px] ${i < errors ? "" : "border border-ink/25"}`}
          style={i < errors ? { background: color } : undefined}
        />
      ))}
    </div>
    <p className={`mt-1.5 ${FIG_LABEL}`}>
      <span className="font-semibold tabular-nums">{errors}</span> {words}
    </p>
  </div>
);

const ErrorFigure = ({ ex }: { ex: PrimerExample }) => {
  const h = perHundred(ex);
  return (
    <figure data-primer-figure="errors" className="m-0 flex flex-wrap gap-x-8 gap-y-4">
      <Hundred errors={h.missed} label="100 resistant genomes" words="called susceptible (VME)" color="var(--series-s)" />
      <Hundred errors={h.flagged} label="100 susceptible genomes" words="called resistant (ME)" color="var(--series-r)" />
    </figure>
  );
};

const SUPPORTS = [
  "Where genomes agree with reported lab calls in public BV-BRC data, and where they do not",
  "Which datasets lean on close relatives to score well",
  "Which markers and datasets are worth follow-up study",
];
const NOT_SUPPORTED = [
  "Choosing a treatment for a patient",
  "Performance in other labs, hospitals, test methods or years",
  "That a marked gene or k-mer causes resistance",
];

export const ScopeFigure = () => (
  <figure data-primer-figure="scope" className="m-0 grid w-full max-w-[40rem] grid-cols-1 gap-x-8 gap-y-3 sm:grid-cols-2">
    <div>
      <p className="text-control font-semibold text-ink">Supports</p>
      <ul className="mt-1 space-y-1">
        {SUPPORTS.map((t) => (
          <li key={t} className="flex gap-2 text-control text-ink">
            <Check aria-hidden="true" size={14} strokeWidth={2.25} className="mt-[3px] shrink-0 text-live-text" />
            {t}
          </li>
        ))}
      </ul>
    </div>
    <div>
      <p className="text-control font-semibold text-ink">Does not support</p>
      <ul className="mt-1 space-y-1">
        {NOT_SUPPORTED.map((t) => (
          <li key={t} className="flex gap-2 text-control text-ink">
            <X aria-hidden="true" size={14} strokeWidth={2.25} className="mt-[3px] shrink-0 text-coral-text" />
            {t}
          </li>
        ))}
      </ul>
    </div>
  </figure>
);

// ---- steps --------------------------------------------------------------------

/** The five steps, with the example's numbers where the report has one. */
export const primerSteps = (m: Manifest, ex: PrimerExample | null = primerExample(m)): PrimerStep[] => {
  const name = ex === null ? null : datasetTitle(ex.row);
  const rule = ex?.row.scm_rules[0];
  const h = ex === null ? null : perHundred(ex);
  return [
    {
      id: "primer-dataset",
      title: "A dataset",
      lead:
        ex === null
          ? "A dataset is one species tested against one antibiotic."
          : `A dataset is one species tested against one antibiotic: ${name}, ${int(ex.row.n)} genomes, ${int(ex.row.n_resistant)} resistant.`,
      body: (
        <>
          <p>
            A lab grows an isolate, a sample of one bacterium, next to the antibiotic. If the drug stops it growing, the lab reports it susceptible (S); if it keeps growing,
            resistant (R). BV-BRC, a public database, holds the genomes of many isolates with these calls. A dataset is every selected genome of one species with a reported R
            or S call for one antibiotic, and each dataset has one report.
          </p>
          {ex === null ? null : (
            <p className="mt-2">
              {name} has {int(ex.row.n)} genomes: {int(ex.row.n_resistant)} resistant and {int(ex.row.n - ex.row.n_resistant)} susceptible.
            </p>
          )}
        </>
      ),
      figure:
        ex === null ? null : (
          <div className="space-y-5">
            <MicPlateStrip mode="cutoff" compact label="How a lab calls R or S on a broth plate (drawing, not data)" />
            <CompositionFigure row={ex.row} />
          </div>
        ),
      caption: "R and S are the calls the lab reported to BV-BRC. Every score in this report is agreement with those calls.",
    },
    {
      id: "primer-feature",
      title: "A genome feature",
      lead: "GRM reads each genome as yes-or-no answers: does it carry this piece of DNA?",
      body: (
        <>
          <p>
            GRM cuts every genome into overlapping 31-letter pieces of DNA (k-mers). Pieces found in exactly the same genomes merge into one feature, a yes-or-no column. A
            learner is a model that learns which columns separate resistant from susceptible genomes, and GRM trains five kinds. It also scores a known-gene rule, which
            needs no training: it calls a genome resistant when it carries a gene listed for the drug in the AMRFinderPlus catalog of known resistance genes.
          </p>
          {ex === null ? null : (
            <p className="mt-2">
              {ex.row.features == null ? "Feature count unavailable." : `${name} has ${int(ex.row.features)} features.`}
              {rule === undefined ? "" : ` One learner, the set covering machine (SCM), writes short yes-or-no rules; its first final-model rule here is “${rule}” (fold rules used for test scores stay unverified).`}
            </p>
          )}
        </>
      ),
      figure: <FeatureFigure />,
      caption:
        "A feature can sit next to the cause of resistance without being the cause: on the same plasmid, a small loop of DNA that bacteria pass to each other, or in the same family of related genomes.",
    },
    {
      id: "primer-splits",
      title: "Two tests",
      lead:
        ex === null
          ? "Each model is scored twice: on a random split, and with whole lineages held out."
          : `${name} scores ${pct(ex.random.balanced_accuracy)} on random splits and ${pct(ex.lineage.balanced_accuracy)} with whole lineages held out.`,
      body: (
        <>
          <p>
            Every score comes from genomes the learner never trained on. Genomes from closely related strains form a lineage, one family of near-identical genomes. A random
            split hides a random fifth of the genomes, so most hidden genomes still have close relatives in training. The lineage split hides whole lineages, so no hidden
            genome has a close relative in training. The drop between the two shows how much a learner relies on recognising relatives.
          </p>
          <p className="mt-2">
            The score is balanced accuracy: the average of the share of resistant genomes called resistant (sensitivity) and the share of susceptible genomes called
            susceptible (specificity). 50% is no better than a coin toss, and 100% gets every call right. A gap between two scores is counted in points: 90% to 85% is 5
            points. Each dataset&apos;s best learner is the one with the highest random-split score among those scored on every isolate. The findings below use it, and one of them sets it
            beside each learner used alone.
          </p>
        </>
      ),
      figure: <SplitFigure ex={ex} />,
      caption: "Squares are genomes, grouped by lineage; the layout is a drawing. Both tests use the same public database, so neither is an external test.",
    },
    {
      id: "primer-errors",
      title: "Reading one result",
      lead:
        ex === null
          ? "Two kinds of error matter: a resistant genome called susceptible, and the reverse."
          : missedSentence(ex),
      body: (
        <>
          {h === null || ex === null ? null : (
            <p className="mb-2">
              With lineages held out, the best learner for {datasetTitle(ex.row)} called {h.caught} of every 100 resistant genomes resistant and {h.cleared} of every 100
              susceptible genomes susceptible.
            </p>
          )}
          <p>
            A resistant genome called susceptible is a very major error (VME): in use, it would mean giving a drug that fails. A susceptible genome called resistant is a
            major error (ME): it would mean giving a broader drug than needed. The site reads them against a VME of {barLabel(BARS.vme)} and an ME of {barLabel(BARS.me)},
            limits adapted from FDA&apos;s 2009 guidance for growth-based susceptibility test systems as a research screen; the Datasets table marks each value against them.
          </p>
        </>
      ),
      figure: ex === null ? null : <ErrorFigure ex={ex} />,
      caption: `Counts per 100, rounded, from the best random-split learner with lineages held out. Limits, adapted from FDA guidance for growth-based tests as a research screen: VME ${barLabel(BARS.vme)}, ME ${barLabel(BARS.me)}.`,
    },
    {
      id: "primer-scope",
      title: "What the numbers support",
      lead: "These are research results on public data, not a validated test.",
      body: (
        <p>
          Every number is internal cross-validation: learners train on part of one public database&apos;s genomes and lab calls and are scored on the rest. No external,
          prospective or clinical validation has been done, so no other lab, new isolates or clinical study has tested them. A feature a learner picks is linked to resistance in
          these genomes. That link alone does not show the feature causes it.
        </p>
      ),
      figure: <ScopeFigure />,
      caption: `${AUDIT_SCOPE}: both test splits come from the same BV-BRC records.`,
    },
  ];
};

// ---- the Overview section ---------------------------------------------------------

/** The anchor of the primer on Overview. */
export const PRIMER_ANCHOR = "primer";

/** The primer as one collapsible section above the findings: collapsed by
 *  default on Overview so readers reach the findings immediately, and open on
 *  click or arrival via #primer / #primer-*. */
export const PrimerSection = ({
  manifest,
  nav,
  firstFinding,
  initialOpen = false,
}: {
  manifest: Manifest;
  nav: Navigator;
  firstFinding: string;
  initialOpen?: boolean;
}) => {
  const [open, setOpen] = useState(initialOpen);
  const bodyId = useId();
  const ex = primerExample(manifest);
  const steps = primerSteps(manifest, ex);
  return (
    <section id={PRIMER_ANCHOR} aria-labelledby={`${PRIMER_ANCHOR}-title`} className="scroll-mt-6 border-t border-hair pt-7">
      <div className="flex flex-wrap items-baseline justify-between gap-x-6 gap-y-1">
        <h2 id={`${PRIMER_ANCHOR}-title`} tabIndex={-1} className={`rounded-sm text-headline font-semibold tracking-tight text-ink ${FOCUS_RING}`}>
          How to read this report
        </h2>
        <div className="flex flex-wrap items-center gap-x-5 gap-y-1">
          <button
            type="button"
            aria-expanded={open}
            aria-controls={open ? bodyId : undefined}
            onClick={() => setOpen((v) => !v)}
            className={`inline-flex min-h-11 items-center gap-1.5 rounded-sm text-control font-medium text-blue transition-colors duration-fast ease-out hover:text-ink ${FOCUS_RING}`}
          >
            {open ? "Hide the 5-step guide" : "Show the 5-step guide"}
            <ChevronDown size={14} strokeWidth={1.75} aria-hidden="true" className={`transition-transform duration-fast ease-out ${open ? "rotate-180" : ""}`} />
          </button>
          <a
            href={`#${firstFinding}`}
            onClick={(e) => {
              e.preventDefault();
              showSection(firstFinding, true);
            }}
            className={`inline-flex min-h-11 items-center gap-1.5 text-control font-medium ${LINK}`}
          >
            Skip to the findings
            <span aria-hidden="true">↓</span>
          </a>
        </div>
      </div>
      <p className="prose-measure mt-2 text-body text-ink">
        New to the terms? Five short steps explain datasets, k-mer features, lineage splits, error rates, and what the numbers support.
        {ex === null ? null : (
          <>
            {" "}
            The examples come from one dataset&apos;s report,{" "}
            <a href={routeHref({ ...nav.route, dataset: ex.row.id })} onClick={inApp(() => nav.openDataset(ex.row.id))} className={LINK}>
              {datasetTitle(ex.row)}
            </a>
            .
          </>
        )}
      </p>
      {open ? (
        <ol id={bodyId} className="mt-6">
          {steps.map((s) => (
            <li
              key={s.id}
              id={s.id}
              className="grid grid-cols-1 gap-x-10 gap-y-4 border-t border-hair py-6 first:border-t-0 first:pt-0 lg:grid-cols-[minmax(0,34rem)_minmax(0,1fr)]"
            >
              <div className="min-w-0">
                <h3 id={`${s.id}-title`} className="text-body font-semibold text-ink">
                  {s.title}
                </h3>
                <div className="prose-measure mt-1.5 text-body text-ink">{s.body}</div>
              </div>
              {s.figure === null ? null : (
                <div className="min-w-0 self-center">
                  {s.figure}
                  <p className="prose-measure mt-3 text-note text-muted-text">{s.caption}</p>
                </div>
              )}
            </li>
          ))}
        </ol>
      ) : null}
    </section>
  );
};
