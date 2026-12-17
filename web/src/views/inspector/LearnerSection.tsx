import { useRef, useState } from "react";
import type { DatasetReport, Learner, LearnerResult, Research, Scheme } from "../../data/schema";
import { int, LEARNER_NAME, LEARNER_ORDER, learnerInSentence, pct } from "../../data/format";
import { BARS } from "../../data/metrics";
import { bestLearner, countsNoCalls, finalScmRuleLines, learnerOf, NO_BEST_LEARNER, nullFolds, outscoringPartial, scoresNullFits, splitAbsence, splitOf, testRuleStatusNote, uncalledOf } from "../../data/derive/dataset";
import { linear, useWidth } from "../../charts/kit";
import { LearnerStripRow, StripAxis } from "../../charts/LearnerStrip";
import { AmrPeerStrip, ErrorLimitGauge } from "../../charts/amr";
import { BarPill, Disclosure, Dot, FactRows, FOCUS_RING, LegendItem, ScrollFrame, Section, Segmented } from "../../ui/primitives";

import type { Resource } from "../../data/load";
import { intervalKey, type RateInterval, type RowIntervals } from "../../data/intervals";
import { SelectiveResearch } from "./SelectiveResearch";
import { leadOver, leadWords, lineageOf, signedPoints, type Baselines, type LineageBaseline } from "../../data/baselines";

const STRIP_MIN = 220;

/** Balanced accuracy, or null for a row that called no isolate. */
const baOf = (l: LearnerResult | undefined): number | null => l?.metrics?.balanced_accuracy ?? null;

/** A balanced accuracy in words: "No call" for a row that called no isolate. */
const baText = (l: LearnerResult | undefined): string => (l?.metrics === null ? "No call" : pct(baOf(l)));

const foldsOf = (l: LearnerResult | undefined): number[] => (l?.fold_balanced_accuracy ?? []).filter((v): v is number => v !== null);

const NULL_FIT: Partial<Record<Learner, string>> = { gbt: "boosting kept no tree", lasso: "the lasso kept no weight" };

/** Share of isolates the row calls, with the count under it; the note under
 *  the table names the null folds behind the rest. */
const CalledCell = ({ r, l }: { r: DatasetReport; l: LearnerResult }) => {
  const uncalled = uncalledOf(l);
  if (uncalled === null || uncalled === 0) return <span className="text-muted-text">All</span>;
  const total = r.counts.samples;
  return (
    <span className="block whitespace-nowrap">
      <span className="block tabular-nums">{pct((total - uncalled) / total)}</span>
      <span className="block text-tiny tabular-nums text-muted-text">
        {int(total - uncalled)} of {int(total)}
      </span>
    </span>
  );
};

/** A rate's offline 95% interval under its value, with the isolates it
 *  counts in a native tooltip; nothing when the row has none. */
const RateRange = ({ ci, of, as }: { ci: RateInterval | null | undefined; of: string; as: string }) =>
  ci === null || ci === undefined ? null : (
    <span className="block whitespace-nowrap text-tiny tabular-nums text-muted-text" title={`${int(ci.x)} of ${int(ci.n)} ${of} isolates called ${as}`}>
      <span className="sr-only">95% interval </span>
      {pct(ci.lo)}–{pct(ci.hi)}
    </span>
  );

/** Null folds in a report that scored them: at 0.5 before no-calls, at the
 *  fold's training prevalence from revision 14; the note under the table
 *  says what that did to the rates. */
const NullFoldCell = ({ l }: { l: LearnerResult }) => {
  const k = nullFolds(l);
  return k === 0 ? <span className="text-muted-text">None</span> : <span className="tabular-nums">{`${int(k)} of ${int(l.fold_complexity.length)}`}</span>;
};

/** For each row with isolates left uncalled on this split, which folds were
 *  null and how many isolates of each class they held. */
const uncalledLines = (r: DatasetReport, rows: readonly (LearnerResult | undefined)[], scheme: Scheme): string[] =>
  rows.flatMap((l) => {
    const n = l === undefined ? null : uncalledOf(l);
    if (l === undefined || n === null || n === 0 || l.no_call === undefined) return [];
    const where = scheme === "random" ? "on random splits" : "with lineages held out";
    const folds = nullFolds(l);
    const why = folds > 0 ? `in ${int(folds)} of ${int(l.fold_complexity.length)} folds ${NULL_FIT[l.learner] ?? "the fit was null"}, so ` : "";
    return [
      `${LEARNER_NAME[l.learner]} ${where}: ${why}${int(l.no_call.resistant)} resistant and ${int(l.no_call.susceptible)} susceptible isolates get no call; ${int(r.counts.samples - n)} of ${int(r.counts.samples)} are called.`,
    ];
  });

/** What lineage identity alone reaches on each split, in words under the
 *  table: on the random split the baseline and its unseen share, read beside
 *  the line under each random-split score; on the lineage split no
 *  difference, as the baseline has nothing of the lineage to read there. */
const lineageBaselineText = (random: LineageBaseline | undefined, lineage: LineageBaseline | undefined): string => {
  const parts: string[] = [];
  if (random !== undefined)
    parts.push(
      `Lineage identity alone, which scores a test genome by the resistant share of its lineage among the fold's training genomes, or by the resistant share of the fold's training genomes when none of them shares its lineage, reaches ${pct(random.balanced_accuracy)} balanced accuracy on the random split, where ${pct(random.unseen_share)} of test genomes (${int(random.unseen)} of ${int(random.n)}) have a lineage no training genome of their fold shares. The line under each random-split score is that score minus this baseline, in points.`,
    );
  if (lineage !== undefined)
    parts.push(
      `With lineages held out, ${pct(lineage.unseen_share)} of test genomes (${int(lineage.unseen)} of ${int(lineage.n)}) have a lineage no training genome of their fold shares, so this baseline has nothing of the lineage to read there and no difference is shown.`,
    );
  return parts.join(" ");
};

export const LearnerSection = ({
  r,
  research,
  intervals,
  baselines = null,
  peerContext,
}: {
  r: DatasetReport;
  research?: Resource<Research>;
  intervals?: RowIntervals;
  /** The baselines file as pinned to this report (baselinesFor), or null. */
  baselines?: Baselines | null;
  /** Peer lineage accuracies in the same drug class for inline context. */
  peerContext?: { poolName: string; peers: readonly number[] };
}) => {
  const [scheme, setScheme] = useState<Scheme>("random");
  const frame = useRef<HTMLDivElement | null>(null);
  const stripBox = useRef<HTMLDivElement | null>(null);
  // Wide, the strip takes what the number columns leave, within bounds; on
  // a phone it fits beside the learner names and the numbers scroll.
  const avail = useWidth(frame, 900);
  const wide = avail >= 640;
  // Wide, the table lays the strip out itself: its column takes the width
  // the number columns leave (they widen with intervals such as
  // "92.6%–100.0%" under VME and ME, and keep to one line), and the strip
  // draws at the width it gets. The strip sits in a box with no width of its
  // own, so it never adds to the table's width and the table fits its frame
  // from the first layout. Until the cell is measured the strip draws at the
  // old 640 px allowance.
  const cellWidth = useWidth(stripBox, avail - 640);
  const stripWidth = wide ? Math.max(STRIP_MIN, Math.min(560, cellWidth)) : Math.max(120, avail - 210);
  // Wide only: the strip's column (at least STRIP_MIN plus its px-2
  // padding), and the box that fills its cell without sizing it.
  const stripColumn = wide ? { width: "100%", minWidth: STRIP_MIN + 16 } : undefined;
  const stripFill = wide ? { width: 0, minWidth: "100%" } : undefined;
  // Wide only: when the cell narrows (the lineage view's wider intervals),
  // the strip keeps its old width until the observer reads the cell again.
  // The cell clips it meanwhile, so it never paints over the next column;
  // settled, the strip ends inside the cell's content box and the clip cuts
  // nothing.
  const stripClip = wide ? "overflow-hidden" : "";
  const random = splitOf(r, "random");
  const lineage = splitOf(r, "lineage");
  const best = bestLearner(r);
  const catalog = learnerOf(r, "random", "catalog");
  const learners = LEARNER_ORDER.filter((l) => random?.learners.some((x) => x.learner === l));
  const all = learners.flatMap((l) => {
    const a = learnerOf(r, "random", l);
    const b = learnerOf(r, "lineage", l);
    return [baOf(a) ?? 1, baOf(b) ?? 1, ...foldsOf(a), ...foldsOf(b)];
  });
  // Dots, not bars, so the axis may start above zero.
  const lo = Math.max(0, Math.floor((Math.min(...all) - 0.02) * 20) / 20);
  const x = linear([lo, 1], [14, stripWidth - 16]);
  const bestLineage = best === undefined ? undefined : learnerOf(r, "lineage", best.learner);

  // Reports with no-call counts (revisions 7 to 13) get the share each row
  // calls; other reports get the null folds they scored, when they have any:
  // at 0.5 before no-calls, at the training prevalence from revision 14.
  const prevalenceScored = scoresNullFits(r);
  const noCalls = countsNoCalls(r);
  const rows = learners.flatMap((l) => [learnerOf(r, "random", l), learnerOf(r, "lineage", l)]);
  const anyUncalled = rows.some((l) => l !== undefined && (uncalledOf(l) ?? 0) > 0);
  const anyWithoutCall = rows.some((l) => l?.metrics === null);
  const anyNullFold = !noCalls && rows.some((l) => l !== undefined && nullFolds(l) > 0);
  const extra = noCalls ? "Called" : anyNullFold ? "Null folds" : null;

  const catalogBa = baOf(catalog);
  const answer =
    best === undefined
      ? learners.some((l) => l !== "catalog")
        ? `${NO_BEST_LEARNER} on every split it ran, so none is marked best; Called gives the share each one calls.`
        : "No learner result is recorded for this dataset."
      : `${LEARNER_NAME[best.learner]} scores ${pct(best.metrics.balanced_accuracy)} on random splits${
          bestLineage === undefined ? "" : ` and ${pct(baOf(bestLineage))} with lineages held out`
        }${catalogBa === null ? "." : `; the known-gene catalog alone scores ${pct(catalogBa)}.`}`;

  // Higher random-split scores that lose to the best learner because they
  // leave isolates uncalled. The note sits outside the error toggle, so it
  // shows in the default view even when the no-calls are on the lineage split.
  const outscoring = best === undefined ? [] : outscoringPartial(r);
  const uncalledWords = (u: { scheme: Scheme; n: number }) => `${int(u.n)} of ${int(r.counts.samples)} isolates ${u.scheme === "random" ? "on random splits" : "with lineages held out"}`;
  const outscoringNote =
    best === undefined || outscoring.length === 0
      ? null
      : `${outscoring
          .map((o) => `${LEARNER_NAME[o.learner]} scores ${pct(o.ba)} on random splits, above ${learnerInSentence(best.learner)}, but gives no call for ${o.uncalled.map(uncalledWords).join(" and ")}.`)
          .join(" ")} The best learner has to be scored on every isolate on every split it ran.`;

  const errorsOf = (l: Learner) => learnerOf(r, scheme, l);
  // The rows the Called column reads, named in words under the table.
  const uncalled = noCalls ? uncalledLines(r, learners.map(errorsOf), scheme) : [];
  const ciOf = (l: Learner) => intervals?.get(intervalKey(scheme, l));
  const anyInterval = learners.some((l) => ciOf(l) !== undefined);
  const randomBase = lineageOf(baselines, "random");
  const lineageBase = lineageOf(baselines, "lineage");
  const baselineText = lineageBaselineText(randomBase, lineageBase);

  const bestLineageBa = baOf(bestLineage);
  const bestForErrors = best === undefined ? undefined : errorsOf(best.learner);
  const bestCi = best === undefined ? undefined : ciOf(best.learner);
  const scmForScheme = learnerOf(r, scheme, "scm");
  const scmTest = scmForScheme ?? learnerOf(r, "random", "scm");
  const scmSplitLabel = scmForScheme !== undefined ? (scheme === "random" ? "random split" : "lineages held out") : "random split";
  const finalRules = finalScmRuleLines(r);
  const jumpToModel = (
    <button
      type="button"
      onClick={() => document.getElementById("ds-model")?.scrollIntoView({ behavior: window.matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth", block: "start" })}
      className={`ui-control-target rounded-sm text-tiny font-medium text-blue hover:underline ${FOCUS_RING}`}
    >
      {finalRules.length === 1 ? "Rule location and sequence ↓" : "Rule locations and sequences ↓"}
    </button>
  );
  const scmPredictionText =
    scmTest === undefined
      ? "Not run."
      : scmTest.metrics === null
        ? `Set covering machine, ${scmSplitLabel}: No call.`
        : `Set covering machine, ${scmSplitLabel}: ${pct(scmTest.metrics.balanced_accuracy)} balanced accuracy (${int(scmTest.metrics.fn)} of ${int(scmTest.metrics.tp + scmTest.metrics.fn)} resistant called susceptible, ${int(scmTest.metrics.fp)} of ${int(scmTest.metrics.tn + scmTest.metrics.fp)} susceptible called resistant).`;

  return (
    <Section
      id="ds-learners"
      title="Learner comparison"
      question="Each row is one learner, a kind of model that calls resistance from the genome. Further right scores higher: a filled dot is the random split, a ring the test on lineages it never saw."
      answer={answer}
      right={
        lineage !== undefined ? (
          <Segmented<Scheme>
            ariaLabel="Errors measured under"
            options={[
              { id: "random", label: "Errors, random split" },
              { id: "lineage", label: "Errors, lineages held out" },
            ]}
            value={scheme}
            onSelect={setScheme}
          />
        ) : undefined
      }
    >
      {peerContext !== undefined && bestLineageBa !== null ? (
        <div className="mb-4">
          <AmrPeerStrip label="Lineage accuracy" value={bestLineageBa} peers={peerContext.peers} poolName={peerContext.poolName} />
        </div>
      ) : null}
      {bestForErrors?.metrics != null ? (
        <div className="mb-5">
          <ErrorLimitGauge
            splitLabel={scheme === "random" ? "random split" : "lineages held out"}
            vme={{ rate: bestForErrors.metrics.vme, low: bestCi?.vme?.lo ?? null, high: bestCi?.vme?.hi ?? null }}
            me={{ rate: bestForErrors.metrics.me, low: bestCi?.me?.lo ?? null, high: bestCi?.me?.hi ?? null }}
          />
          <p className="type-note mt-2">
            The limits under VME and ME are a screen adapted from FDA&apos;s 2009 guidance for growth-based susceptibility test systems.
          </p>
        </div>
      ) : null}
      <div className="mb-3 flex flex-wrap gap-x-5 gap-y-1">
        <LegendItem swatch={<Dot color="var(--chart-mark)" />} name="Random split, pooled" />
        {lineage !== undefined ? <LegendItem swatch={<Dot color="var(--chart-mark)" ring />} name="Lineages held out, pooled" /> : null}
        <LegendItem swatch={<span className="inline-block h-2 w-2 rounded-full bg-[color:var(--chart-mark)] opacity-40" />} name="Single folds" />
        {catalog !== undefined ? <LegendItem swatch={<span className="inline-block h-0 w-4 border-t-2 border-dashed border-ink/55" />} name="Catalog" /> : null}
      </div>
      {outscoringNote === null ? null : <p className="type-note mb-3">{outscoringNote}</p>}
      <div ref={frame}>
      <ScrollFrame label="Learner comparison">
        <table className={`w-full border-collapse text-control ${wide ? "whitespace-nowrap" : ""}`}>
          <thead>
            <tr className="border-b border-hair text-left">
              <th scope="col" className="px-2 py-2 text-tiny font-medium text-blue">
                Learner
              </th>
              <th scope="col" className={`px-2 py-1 text-tiny font-medium text-blue ${stripClip}`} style={stripColumn}>
                <span className="sr-only">Balanced accuracy, </span>
                <div ref={stripBox} style={stripFill}>
                  <StripAxis x={x} width={stripWidth} />
                </div>
              </th>
              {["Random", "Lineages held out", "VME", "ME", ...(extra === null ? [] : [extra]), "AUROC"].map((h) => (
                <th key={h} scope="col" className="whitespace-nowrap px-2 py-2 text-right text-tiny font-medium text-blue">
                  {h}
                  {h === "VME" ? (
                    <span className="block font-normal text-muted-text">≤1.5%</span>
                  ) : h === "ME" ? (
                    <span className="block font-normal text-muted-text">≤3%</span>
                  ) : h === "Random" && randomBase !== undefined ? (
                    <span className="block font-normal text-muted-text" data-baseline="lineage-header">
                      lineage {pct(randomBase.balanced_accuracy)}
                    </span>
                  ) : null}
                </th>
              ))}
            </tr>
          </thead>
          <tbody>
            {learners.map((l) => {
              const a = learnerOf(r, "random", l);
              const b = learnerOf(r, "lineage", l);
              const e = errorsOf(l);
              const m = e?.metrics;
              const isBest = best?.learner === l;
              return (
                <tr key={l} className="border-b border-hair">
                  <th scope="row" className="whitespace-nowrap px-2 py-1 text-left font-medium text-ink">
                    {LEARNER_NAME[l]}
                    {isBest ? <span className="ml-2 text-tiny font-medium text-blue">Best</span> : null}
                  </th>
                  <td className={`px-2 py-0.5 ${stripClip}`}>
                    <div style={stripFill}>
                      <LearnerStripRow
                        x={x}
                        width={stripWidth}
                        random={baOf(a)}
                        lineage={l === "catalog" ? null : baOf(b)}
                        foldsRandom={foldsOf(a)}
                        foldsLineage={foldsOf(b)}
                        catalog={catalogBa}
                        label={`${LEARNER_NAME[l]}: ${baText(a)} random${b === undefined || l === "catalog" ? "" : `, ${baText(b)} lineages held out`}`}
                      />
                    </div>
                  </td>
                  <td className={`px-2 py-1 text-right tabular-nums ${a?.metrics === null ? "text-muted-text" : ""}`}>
                    {baText(a)}
                    {randomBase === undefined || baOf(a) === null ? null : (
                      <span className="block text-tiny text-muted-text" data-baseline="lineage-lead">
                        <span aria-hidden="true">{signedPoints(leadOver(baOf(a)!, randomBase.balanced_accuracy))}</span>
                        <span className="sr-only"> {leadWords(leadOver(baOf(a)!, randomBase.balanced_accuracy), "lineage identity alone")}</span>
                      </span>
                    )}
                  </td>
                  <td className={`px-2 py-1 text-right tabular-nums ${b?.metrics === null ? "text-muted-text" : ""}`}>
                    {l === "catalog" ? (
                      <span className="text-muted-text">
                        {baText(a)}
                        <span className="sr-only">, the same score: the catalog does not train</span>
                      </span>
                    ) : (
                      baText(b)
                    )}
                  </td>
                  {m === undefined ? (
                    <>
                      <td className="px-2 py-1 text-right">–</td>
                      <td className="px-2 py-1 text-right">–</td>
                    </>
                  ) : m === null ? (
                    <>
                      <td className="px-2 py-1 text-right text-muted-text">No call</td>
                      <td className="px-2 py-1 text-right text-muted-text">No call</td>
                    </>
                  ) : (
                    <>
                      <td className="px-2 py-1 text-right">
                        <BarPill value={m.vme} bar={BARS.vme} />
                        <RateRange ci={ciOf(l)?.vme} of="resistant" as="susceptible" />
                      </td>
                      <td className="px-2 py-1 text-right">
                        <BarPill value={m.me} bar={BARS.me} />
                        <RateRange ci={ciOf(l)?.me} of="susceptible" as="resistant" />
                      </td>
                    </>
                  )}
                  {extra === null ? null : (
                    <td className="px-2 py-1 text-right">{e === undefined ? "–" : noCalls ? <CalledCell r={r} l={e} /> : <NullFoldCell l={e} />}</td>
                  )}
                  <td className="px-2 py-1 text-right tabular-nums">{m?.auroc === null || m?.auroc === undefined ? <span aria-label="AUROC unavailable">–</span> : m.auroc.toFixed(3)}</td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </ScrollFrame>
      </div>
      {scmTest !== undefined || finalRules.length > 0 ? (
        <div data-rule-provenance="" className="mt-4 border-t border-hair pt-3">
          <FactRows
            rows={[
              { label: "Test prediction", value: scmPredictionText },
              {
                label: "Test model rule",
                value: (
                  <>
                    <strong className="font-semibold text-coral-text">Unverified</strong>. {testRuleStatusNote(r)}
                  </>
                ),
              },
              {
                label: "Final model",
                value:
                  finalRules.length === 0 ? (
                    `No rule found (fitted on all ${int(r.counts.samples)} isolates).`
                  ) : finalRules.length === 1 ? (
                    <div className="space-y-1">
                      <p>
                        {finalRules[0]} (fitted on all {int(r.counts.samples)} isolates).
                      </p>
                      {jumpToModel}
                    </div>
                  ) : (
                    <div className="space-y-1">
                      <p>
                        Calls resistant when {r.models.scm.kind === "disjunction" ? `any of ${finalRules.length} rules holds` : `all ${finalRules.length} rules hold`} (fitted on all {int(r.counts.samples)} isolates):
                      </p>
                      <ol className="list-decimal space-y-0.5 pl-5">
                        {finalRules.map((line, i) => (
                          <li key={`${i}-${line}`} className="break-words">
                            {line}
                          </li>
                        ))}
                      </ol>
                      {jumpToModel}
                    </div>
                  ),
              },
            ]}
          />
        </div>
      ) : null}
      {anyUncalled || anyWithoutCall || anyInterval || anyNullFold ? (
        <p className="type-note mt-2">
          {anyUncalled
            ? "A fold where boosting kept no tree, or the lasso kept no weight, gets no call: every rate covers the isolates called, and Called gives their share. "
            : ""}
          {anyWithoutCall ? "A learner that calls no isolate on a split has no rate there and shows No call. " : ""}
          {anyInterval
            ? "Under VME and ME, the 95% Clopper-Pearson interval from this report's own counts: VME over the resistant isolates the row called, ME over the susceptible ones; a range's tooltip gives its counts. It treats the isolates as independent and reflects which ones happened to be sampled, not calibration or clinical performance. "
            : ""}
          {anyNullFold
            ? prevalenceScored
              ? "A fold where boosting kept no tree, or the lasso kept no weight, predicts its training isolates' resistant share for each isolate it holds, and the 0.5 cutoff calls that score like any other; Null folds counts those folds, and every rate includes them."
              : "This report scored a fold where boosting kept no tree, or the lasso kept no weight, at 0.5, which the 0.5 cutoff calls resistant; Null folds counts those folds, and every rate includes them."
            : ""}
        </p>
      ) : null}
      {lineage === undefined ? (
        <p className="type-note mt-2">No lineage-held-out result: {splitAbsence(r, "lineage") ?? ""}</p>
      ) : null}
      {bestForErrors?.metrics == null ? (
        <p className="type-note mt-2">
          The limits under VME and ME are a screen adapted from FDA&apos;s 2009 guidance for growth-based susceptibility test systems.
        </p>
      ) : null}
      <div className="mt-2">
        <Disclosure label="How folds and AUROC are computed" ruled={false}>
          <p className="type-note">
            The genomes are cut into {random?.folds ?? 5} parts (folds), and each part is held out once while the model trains on the rest. Balanced accuracy pools those held-out
            predictions; faint dots are the single folds. AUROC is how well the scores rank resistant isolates above susceptible ones, from 0.5 for chance to 1 for a perfect ranking.
            {lineage !== undefined ? ` With lineages held out, each of the ${lineage.n_groups} lineages goes whole to one fold.` : ""}
          </p>
        </Disclosure>
      </div>
      {baselineText === "" ? null : (
        <p className="type-note mt-1.5" data-baseline="lineage-note">
          {baselineText}
        </p>
      )}
      {uncalled.length === 0 ? null : (
        <ul className="type-note mt-1.5 list-disc space-y-0.5 pl-5">
          {uncalled.map((line) => (
            <li key={line}>{line}</li>
          ))}
        </ul>
      )}
      {r.splits.some((split) => split.learners.some((l) => l.conformal.length > 0)) ? (
        <p className="type-note mt-4">This report's cannot-call rates came from pooled out-of-fold scores with no separate calibration set, so they are not shown as conformal results.</p>
      ) : null}
      {research === undefined ? null : <SelectiveResearch r={r} research={research} />}
    </Section>
  );
};
