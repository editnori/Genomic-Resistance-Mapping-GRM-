// What GRM found: a five-step primer for a reader new to the terms, then the
// report in ten numbered sections. The data behind the reports, then the
// eight findings Present shares, each with its lead, a figure, a caption that
// says what a mark is, and short notes on coverage in view; last, the limits
// every number shares. The panel section also holds every panel result;
// /tests lands on it through the #panels anchor.

import { useEffect, useId, useMemo, useState, type ReactNode } from "react";
import { ChevronDown } from "lucide-react";
import type { Manifest } from "../data/schema";
import { int, plural } from "../data/format";
import type { Navigator } from "../app/router";
import { ViewHeader } from "../ui/ViewHeader";
import { FOCUS_RING, PanelState, VIEW_SHELL } from "../ui/primitives";
import { AUDIT_READING, AUDIT_SCOPE } from "../ui/EvaluationNotice";
import { PRIMER_ANCHOR, PrimerSection } from "./primer";
import { Takeaways } from "./Takeaways";
import { useMicBaselines } from "../data/load";
import { micConstants } from "../data/baselines";
import { AuditReasons, FINDINGS, inApp, LINK, methodsHref, openMethodsAt, ReportLine, SectionHeading, selectionCap, showSection, STATUS_LINK, type Finding, type FindingMore } from "./findings";

/** The anchor of the panel section, where /tests redirects. */
export const PANELS_ANCHOR = "panels";
/** The anchor of the closing section, where the status line's scope links. */
export const LIMITS_ANCHOR = "limits";

/** What the site is and the question it answers, above every chart. */
const OVERVIEW_PURPOSE =
  "A lab grows a bacterium against an antibiotic and reports it resistant (R) or susceptible (S). GRM (Genomic Resistance Mapping) reads those public lab reports and asks how well the bacterium's genome, its full DNA sequence, predicts that lab result.";

/** Supporting evidence under one explicit control, open on arrival from a
 *  link that names it. */
const More = ({ label, open: initial, first = true, children }: { label: string; open: boolean; first?: boolean; children: ReactNode }) => {
  const [open, setOpen] = useState(initial);
  const id = useId();
  return (
    <div className={first ? "mt-6" : "mt-1"}>
      <button
        type="button"
        aria-expanded={open}
        aria-controls={open ? id : undefined}
        onClick={() => setOpen((v) => !v)}
        className={`inline-flex min-h-11 items-center gap-1.5 rounded-sm text-control font-medium text-blue transition-colors duration-fast ease-out hover:text-ink ${FOCUS_RING}`}
      >
        {open ? `Hide ${label.toLowerCase()}` : `Show ${label.toLowerCase()}`}
        <ChevronDown size={14} strokeWidth={1.75} aria-hidden="true" className={`transition-transform duration-fast ease-out ${open ? "rotate-180" : ""}`} />
      </button>
      {open ? (
        <div id={id} className="motion-disclosure-in mt-4 text-note text-ink">
          {children}
        </div>
      ) : null}
    </div>
  );
};

/** One finding as a report section: heading, lead, then the figure with its
 *  caption and notes as one unit, on the heading's left edge: at most 60rem
 *  wide when it is a plot with a legend, across the width when it is a
 *  strip. */
const ReportSection = ({ n, finding, open }: { n: number; finding: Finding; open: boolean }) => {
  const figure = typeof finding.figure === "function" ? finding.figure({}) : finding.figure;
  const extras: readonly FindingMore[] = [
    ...(finding.notesFold === undefined ? [] : [finding.notesFold]),
    ...(finding.more === undefined ? [] : Array.isArray(finding.more) ? finding.more : [finding.more]),
  ];
  return (
    <section id={finding.id} aria-labelledby={`${finding.id}-title`} className="scroll-mt-6 border-t border-hair pt-7">
      <SectionHeading id={finding.id} n={n}>
        {finding.title}
      </SectionHeading>
      <p className="prose-measure mt-2 text-body text-ink">{finding.result}</p>
      <div className={finding.span === "unit" ? "mt-6 w-full max-w-[60rem]" : "mt-6"}>
        {figure === null || figure === undefined ? null : <div className="min-w-0">{figure}</div>}
        <p className={`prose-measure text-note text-muted-text ${figure === null || figure === undefined ? "" : "mt-3"}`}>{finding.caption}</p>
        {finding.note}
      </div>
      {extras.map((m: FindingMore, i: number) => (
        <More key={m.label} label={m.label} open={open && m === (Array.isArray(finding.more) ? finding.more[0] : finding.more)} first={i === 0}>
          {m.body}
        </More>
      ))}
    </section>
  );
};

/** The limits every number shares, and where the audit lives. */
const Limits = ({ n, manifest, nav }: { n: number; manifest: Manifest; nav: Navigator }) => {
  const { cap, capped } = selectionCap(manifest);
  return (
    <section id={LIMITS_ANCHOR} aria-labelledby={`${LIMITS_ANCHOR}-title`} className="scroll-mt-6 border-t border-hair pt-7">
      <SectionHeading id={LIMITS_ANCHOR} n={n}>
        Limits
      </SectionHeading>
      <ul className="prose-measure mt-3 list-disc space-y-2 pl-5 text-body text-ink">
        <li>
          Every number here, except those on newly deposited genomes, earlier-vs-later public dates, and another public database, is internal cross-validation on public BV-BRC genomes: learners train on part of
          the genomes and are scored on the rest, against the resistant and susceptible calls BV-BRC reports.
        </li>
        <li>
          {capped
            ? `The genomes are a selection: at most ${int(cap)} per species in this run, and fewer where genomes failed QC or had no FASTA file.`
            : "The genomes are a selection, reduced where genomes failed QC or had no FASTA file."}
        </li>
        <li>
          No external, prospective, or clinical validation has been done: the retrospective comparisons do not establish performance in an independent lab or in patient care.
          The newly deposited genomes come from the same database as the cohorts, and the NCBI Pathogen Detection set shares BioProjects with BV-BRC training in <em>S. enterica</em> and{" "}
          <em>C. coli</em>. The NCBI comparison&apos;s rule reads recall and log loss, not specificity, so meeting it does not mean a model met both research error limits. {AUDIT_READING}
        </li>
      </ul>
      <p className="mt-3 text-control">
        <a href={methodsHref("m-audit")} onClick={inApp(() => openMethodsAt(nav, "m-audit"))} className={`inline-flex min-h-11 items-center gap-1.5 font-medium ${LINK}`}>
          See the evaluation audit in Methods
          <span aria-hidden="true">→</span>
        </a>
      </p>
    </section>
  );
};

export const OverviewView = ({ manifest, nav }: { manifest: Manifest; nav: Navigator }) => {
  const curated = manifest.species.reduce((a, s) => a + s.datasets_curated, 0);
  // Read once per mount: a link to one section, such as /tests landing on
  // the panel evidence, scrolls the view's own scroll owner there.
  const [hash] = useState(() => (typeof window === "undefined" ? "" : decodeURIComponent(window.location.hash.slice(1))));
  useEffect(() => {
    if (hash !== "") document.getElementById(hash)?.scrollIntoView?.({ block: "start" });
  }, [hash]);
  // Optional: with no baselines files the MIC finding shows the model alone.
  const files = useMicBaselines(manifest);
  const constants = useMemo(() => (files.status === "ready" ? micConstants(manifest.datasets, files.data, manifest.evaluation_revision) : undefined), [files, manifest]);
  const findings = FINDINGS.map((build) => build(manifest, { page: true, nav, micConstants: constants }));

  return (
    <div className={`${VIEW_SHELL} pb-16 pt-8`}>
      <ViewHeader
        title="What GRM found"
        purpose={OVERVIEW_PURPOSE}
        status={
          <ReportLine
            manifest={manifest}
            scope={
              <a
                href={`#${LIMITS_ANCHOR}`}
                onClick={(e) => {
                  e.preventDefault();
                  showSection(LIMITS_ANCHOR, true);
                }}
                className={STATUS_LINK}
              >
                {AUDIT_SCOPE}
              </a>
            }
          />
        }
      />
      <AuditReasons manifest={manifest} />
      {manifest.datasets.length === 0 ? (
        <div className="mt-8">
          <PanelState kind="empty" title="No dataset has a report yet" message={`${plural(curated, "dataset")} passed curation. A report appears when \`grm learn\` finishes training on its species.`} />
        </div>
      ) : (
        <div className="mt-10 space-y-12">
          <Takeaways manifest={manifest} micConstants={constants} />
          <PrimerSection manifest={manifest} nav={nav} firstFinding={findings[0]!.id} initialOpen={hash === PRIMER_ANCHOR || hash.startsWith("primer-")} />
          {findings.map((f, i) => (
            <ReportSection key={f.id} n={i + 1} finding={f} open={f.id === PANELS_ANCHOR && hash === PANELS_ANCHOR} />
          ))}
          <Limits n={findings.length + 1} manifest={manifest} nav={nav} />
        </div>
      )}
    </div>
  );
};
