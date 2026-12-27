import { isRate } from "../../charts/amr/isRate";
import { Fragment } from "react";
import type { DatasetReport, GroupRow, PanelResult } from "../../data/schema";
import { int, pct, plural } from "../../data/format";
import { BARS } from "../../data/metrics";
import { catalogRuleWords, featureLabel, featureWhere, unexplained } from "../../data/derive/dataset";
import { notScored } from "../../data/derive/tests";
import { PanelDesigner } from "./PanelDesigner";
import { DataTable, type Column } from "../../ui/DataTable";
import { BarPill, PanelState, ScrollFrame, Section } from "../../ui/primitives";

/** A class list such as "lincosamide/oxazolidinone/phenicol" that may break
 *  after each "/", so it wraps in its cell rather than widen the table. */
const SlashBreaks = ({ text }: { text: string }) => (
  <>
    {text.split("/").map((part, i) =>
      i === 0 ? (
        part
      ) : (
        <Fragment key={i}>
          /<wbr />
          {part}
        </Fragment>
      ),
    )}
  </>
);

const groupColumns: Column<GroupRow>[] = [
  { id: "group", header: "Gene group", sortValue: (g) => g.group, firstDir: "asc", cell: (g) => g.group },
  { id: "class", header: "Class", sortValue: (g) => g.class, firstDir: "asc", cell: (g) => <span className="text-muted-text"><SlashBreaks text={g.class?.toLowerCase() ?? "Unavailable"} /></span> },
  { id: "subclass", header: "Subclass", sortValue: (g) => g.subclass, firstDir: "asc", cell: (g) => <span className="whitespace-normal break-words text-muted-text"><SlashBreaks text={g.subclass?.toLowerCase() ?? "Unavailable"} /></span> },
  { id: "r", header: "Resistant carriers", align: "right", sortValue: (g) => g.n_resistant, cell: (g) => g.n_resistant == null ? "Unavailable" : int(g.n_resistant) },
  { id: "s", header: "Susceptible carriers", align: "right", sortValue: (g) => g.n_susceptible, cell: (g) => g.n_susceptible == null ? "Unavailable" : int(g.n_susceptible) },
  {
    id: "rule",
    header: "Counts for the rule",
    sortValue: (g) => (g.counts_for_rule ? 1 : 0),
    cell: (g) => (g.counts_for_rule == null ? "Unavailable" : g.counts_for_rule ? "Yes" : <span className="text-muted-text">No</span>),
  },
];

const PanelBlock = ({ r, panel }: { r: DatasetReport; panel: PanelResult }) => {
  const u = unexplained(r, panel);
  const missed = u.missed;
  const m = panel.metrics;
  return (
    <article className="border-t border-hair py-4">
      <h4 className="text-body font-semibold text-ink">{panel.name}</h4>
      {panel.mirrors ? <p className="text-note text-muted-text">Mirrors {panel.mirrors}.</p> : null}
      {m.n === undefined ? (
        <p>Exact panel counts unavailable.</p>
      ) : !panel.detected ? (
        <p>Panel annotations unavailable. The panel flags {int(m.tp)} of {int(m.tp + m.fn)} resistant isolates and {int(m.fp)} of {int(m.fp + m.tn)} susceptible ones.</p>
      ) : u.perSample && missed !== null ? (
        <p className="mt-3 text-body text-ink">
          The panel&apos;s targets are absent from {int(missed)} of {int(m.tp + m.fn)} resistant isolates
          {panel.detected.length > 0 ? `; found: ${panel.detected.map(([g, res]) => `${g} in ${int(res)}`).join(", ")} resistant isolates` : "; none of its targets occurs here"}.
        </p>
      ) : (
        <p className="mt-3 text-body text-ink">
          The probes flag {int(m.tp)} of {int(m.tp + m.fn)} resistant isolates and {int(m.fp)} of {int(m.fp + m.tn)} susceptible ones. The report carries no per-isolate probe calls, so the {int(m.fn)} resistant isolates the probes miss cannot be examined here.
        </p>
      )}
      {panel.no_call != null ? (
        <p className="mt-2 text-body text-ink">
          {m.n === undefined || !panel.detected
            ? `No call for ${int(panel.no_call.resistant)} resistant and ${int(panel.no_call.susceptible)} susceptible isolates.`
            : panel.no_call.resistant + panel.no_call.susceptible === 0
            ? `Every one of the ${int(r.counts.samples)} isolates gets a probe call.`
            : `The probes give no call for ${int(panel.no_call.resistant)} resistant and ${int(panel.no_call.susceptible)} susceptible isolates, whose genomes carry none of the probe k-mers, so sensitivity and specificity cover ${int(m.n)} of ${int(r.counts.samples)} isolates.`}
        </p>
      ) : null}
      {u.perSample && missed !== null && missed > 0 ? (
        u.features.length === 0 ? (
          <p className="type-note mt-1">No model feature is more common in the missed isolates than in susceptible ones.</p>
        ) : (
          <div className="mt-3">
            <h5 className="text-control font-medium text-ink">Model features the {int(missed)} missed isolates carry more often than susceptible isolates do</h5>
            <ScrollFrame label={`Features in isolates ${panel.name} misses`}>
              <table className="mt-1 w-full border-collapse text-control">
                <thead>
                  <tr className="border-b border-hair">
                    {["Feature", "Where", "In missed", "In susceptible"].map((h, i) => (
                      <th key={h} scope="col" className={`whitespace-nowrap px-2 py-2 text-tiny font-medium text-blue ${i >= 2 ? "text-right" : "text-left"}`}>
                        {h}
                      </th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {u.features.map((f) => (
                    <tr key={f.feature} className="border-b border-hair">
                      <td className="px-2 py-1.5 font-medium">
                        {featureLabel(f.card, f.feature)}
                        {f.alike > 0 ? <span className="block text-tiny font-normal text-muted-text">and {plural(f.alike, "more feature")} in the same gene</span> : null}
                      </td>
                      <td className="px-2 py-1.5 text-muted-text">{featureWhere(f.card, f.feature) ?? "Not placed"}</td>
                      <td className="whitespace-nowrap px-2 py-1.5 text-right tabular-nums">
                        {int(f.inMissed)} of {int(missed)} ({pct(f.inMissed / missed, 0)})
                      </td>
                      <td className="whitespace-nowrap px-2 py-1.5 text-right tabular-nums">
                        {int(f.inSusceptible)} of {int(u.susceptible)} ({pct(u.susceptible > 0 ? f.inSusceptible / u.susceptible : null, 1)})
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </ScrollFrame>
          </div>
        )
      ) : null}
    </article>
  );
};

export const MechanismSection = ({ r }: { r: DatasetReport }) => {
  const cat = r.catalog;
  const unsupported = r.unsupported_assays ?? [];
  const tests = [...(cat == null ? [] : [{ id: "catalog", name: "Catalog", metrics: cat.metrics, no_call: undefined }]), ...r.panels].map((t) => {
    const m = t.metrics;
    const resistant = r.counts.resistant - (t.no_call?.resistant ?? 0);
    const susceptible = r.counts.susceptible - (t.no_call?.susceptible ?? 0);
    const rate = (v: number | null | undefined, n: number) => n > 0 && isRate(v) ? v : null;
    return { ...t, metrics: {
      sensitivity: rate(m.sensitivity, resistant), specificity: rate(m.specificity, susceptible),
      vme: rate(m.vme, resistant), me: rate(m.me, susceptible),
    } };
  });
  return (
    <Section
      id="ds-mechanisms"
      title="Genes and panels"
      question="These tests skip the learners and look only for known resistance genes: the catalog rule checks every known gene for the drug, and each simulated PCR panel checks the few a lab assay targets. Sensitivity is the share of resistant isolates a test flags; specificity is the share of susceptible isolates it leaves unflagged."
      answer={
        cat === undefined ? "Catalog result unavailable." : cat === null
          ? `The catalog has no acquired-gene rule for ${r.antibiotic}.`
          : catalogRuleWords(cat.rule)
      }
    >
      {cat == null ? null : <p className="type-note">Catalog-containment rule · AMRFinderPlus catalog database {cat.version}</p>}
      {tests.length === 0 ? null : (
        <ScrollFrame label="Gene and panel results">
          <table className="mt-3 w-full border-collapse text-control">
            <thead>
              <tr className="border-b border-hair">
                {["Test", "Sensitivity", "Specificity", "VME ≤1.5%", "ME ≤3%"].map((h, i) => <th key={h} scope="col" className={`whitespace-nowrap px-2 py-2 text-tiny font-medium text-blue ${i === 0 ? "text-left" : "text-right"}`}>{h}</th>)}
              </tr>
            </thead>
            <tbody>
              {tests.map((t) => <tr key={t.id} className="border-b border-hair">
                <th scope="row" className="min-w-[10rem] px-2 py-2 text-left font-medium">{t.name}</th>
                <td className="px-2 py-2 text-right tabular-nums">{pct(t.metrics.sensitivity)}</td>
                <td className="px-2 py-2 text-right tabular-nums">{pct(t.metrics.specificity)}</td>
                <td className="px-2 py-2 text-right">
                  {t.metrics.vme === null ? "Unavailable" : <BarPill value={t.metrics.vme} bar={BARS.vme} />}
                </td>
                <td className="px-2 py-2 text-right">
                  {t.metrics.me === null ? "Unavailable" : <BarPill value={t.metrics.me} bar={BARS.me} />}
                </td>
              </tr>)}
            </tbody>
          </table>
        </ScrollFrame>
      )}
      {tests.length === 0 ? null : <p className="type-note mt-2">The limits under VME and ME are a screen adapted from FDA&apos;s 2009 guidance for growth-based susceptibility test systems.</p>}
      <div className="mt-6">
        <h3 className="text-control font-semibold text-ink">Simulated PCR panels</h3>
        {r.panels.length === 0 && unsupported.length === 0 ? (
          <div className="mt-2">
            <PanelState kind="empty" title={`No simulated panel result is available for ${r.antibiotic}`} message="Panels cover carbapenems, extended-spectrum cephalosporins, methicillin, vancomycin, and colistin." />
          </div>
        ) : (
          <>
            {r.panels.map((p) => (
              <PanelBlock key={p.id} r={r} panel={p} />
            ))}
            {unsupported.map((a) => (
              <article key={a.id} className="border-t border-hair py-4">
                <h4 className="text-body font-semibold text-ink">{a.name}</h4>
                <p className="text-note text-muted-text">Mirrors {a.mirrors}.</p>
                <p className="mt-2 text-body text-ink">{notScored(a.reason)} No sensitivity or specificity is reported for this assay.</p>
              </article>
            ))}
          </>
        )}
      </div>
      <PanelDesigner r={r} />
      {cat == null ? null : (
        <div className="mt-8">
          <h3 className="mb-3 text-body font-semibold text-ink">Catalog gene groups</h3>
          <DataTable label="Catalog gene groups" rows={cat.groups} columns={groupColumns} rowKey={(g) => g.group} initialSort={{ id: "r", dir: "desc" }} empty={<p className="type-note">No catalog gene occurs in these isolates.</p>} />
          {cat.groups.length === 0 ? null : (
            <p className="type-note mt-2">Counts for the rule says whether the gene&apos;s class or subclass satisfies the known-gene rule for this drug; a carrier of any such gene is called resistant.</p>
          )}
        </div>
      )}
    </Section>
  );
};
