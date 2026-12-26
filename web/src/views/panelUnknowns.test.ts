import { createElement } from "react";
import { renderToStaticMarkup } from "react-dom/server";
import { expect, it } from "vitest";
import { classPools, distinctResistant, joinPanels, noCallWords, pool } from "../data/derive/tests";
import { classMinimum } from "../data/derive/overview";
import type { CatalogRow, PanelSummaryRow } from "../data/schema";
import { parseManifest } from "../data/validate";
import { PanelEvidence } from "./PanelEvidence";
import { PanelFigure, panelsFinding } from "./findings";

const zero = { sensitivity: 0, specificity: 0, balanced_accuracy: 0, vme: 0, me: 0, auroc: null };
const unknown = { ...zero, sensitivity: null, specificity: null, balanced_accuracy: null, me: null };
const dataset: CatalogRow = {
  mic_essential_agreement: null, kover: null,
  id: "example", species: "Example species", species_slug: "example", antibiotic: "example", drug_class: "example",
  n: 9, n_resistant: 4, best_random: 0, best_lineage: null, best_learner: "cart", catalog: null,
  learners: [{ learner: "cart", random: zero, lineage: null }], scm_rules: [], panels: [["example", unknown]],
};
const panel: PanelSummaryRow = {
  panel: "example", name: "Example", dataset: dataset.id, species: dataset.species, antibiotic: dataset.antibiotic,
  metrics: unknown, best_model: zero, best_learner: "cart",
};
const read = (metadata = {}, summary = {}) => parseManifest({
  schema: 2, generated_at: "", amr_records: 0, amrfinder_version: "", funnel: {}, species: [], k: null,
  datasets: [{ ...dataset, ...metadata }], panels: [{ ...panel, ...summary }],
});

it("keeps unavailable legacy counts out of arithmetic and renders mixed rates", () => {
  const m = read();
  const row = joinPanels(m)[0]!;
  const measured = joinPanels(read({}, { metrics: zero }))[0]!;
  expect(measured).toMatchObject({ caught: 0, falseCalls: 5 });
  expect(row).toMatchObject({ caught: null, falseCalls: null });
  expect(pool([measured, row])).toMatchObject({ caught: null, falseCalls: null });
  expect(classPools([row, measured])[0]?.caught).toBe(0);
  const html = renderToStaticMarkup(createElement(PanelEvidence, { manifest: m }));
  expect(html).toContain("Unavailable");
  expect(html).toContain("0.0%");
  expect(html).not.toMatch(/NaN|5 of 5|Infinity/);
});

it("prefers exact counts even when rates are unavailable", () => {
  const counts = { n: 9, tp: 3, fn: 1, tn: 5, fp: 0 };
  expect(joinPanels(read({}, { counts }))[0]).toMatchObject({ caught: 3, falseCalls: 0 });
});

it("allows omitted, null or zero metadata while retaining required totals", () => {
  for (const key of ["min_class", "features", "lineages", "labels_from_mic", "labels_from_mic_excluded"]) {
    for (const value of [null, 0]) expect(read({ [key]: value }).datasets[0]).toHaveProperty(key, value);
    expect(() => read({ [key]: -1 })).toThrow(key);
  }
  expect(classMinimum(read().datasets)).toEqual({ kind: "value", value: 25 });
  expect(classMinimum(read({ min_class: null }).datasets)).toEqual({ kind: "unknown" });
  for (const key of ["n", "n_resistant"]) expect(() => read({ [key]: null })).toThrow(key);
  expect(() => read({}, { metrics: null })).toThrow("metrics");
});

it("preserves six explicit null rates in both panel locations", () => {
  const absent = { ...unknown, vme: null };
  const entry: CatalogRow = { ...dataset, panels: [[panel.panel, absent]] };
  const summary: PanelSummaryRow = { ...panel, metrics: absent };
  const parsed = read(entry, summary);
  expect(parsed.datasets[0]?.panels[0]?.[1]).toStrictEqual(absent);
  expect(parsed.panels[0]?.metrics).toStrictEqual(absent);
});

it("does not add deferred isolates to catalog totals when counts are absent", () => {
  const m = read({}, { no_call: { resistant: 4, susceptible: 1 } });
  const html = renderToStaticMarkup(createElement(PanelEvidence, { manifest: m }));
  expect(html).toContain("4 distinct resistant isolates");
  expect(joinPanels(m)[0]).toMatchObject({ resistant: 4, modelResistant: 4, calledResistant: 0 });
});

it("does not call an unreported no-call group None with incomplete coverage", () => {
  const m = read({}, { counts: { n: 7, tp: 1, fn: 1, tn: 5, fp: 0 } });
  const html = renderToStaticMarkup(createElement(PanelEvidence, { manifest: m }));
  expect(html).not.toContain(">None<");
  expect(joinPanels(m)[0]).toMatchObject({ caught: 1, calledResistant: 2, resistant: 4, modelResistant: 4 });
});

const partial = { n: 7, tp: 1, fn: 1, tn: 5, fp: 0 };
const complete = { n: 9, tp: 0, fn: 4, tn: 5, fp: 0 };
const none = { resistant: 0, susceptible: 0 };

it("subtracts both deferrals before rebuilding legacy counts and preserves zero rates", () => {
  const m = read({}, { metrics: zero, no_call: { resistant: 4, susceptible: 1 } });
  expect(joinPanels(m)[0]).toMatchObject({
    resistant: 4, susceptible: 5, calledResistant: 0, calledSusceptible: 4,
    caught: 0, falseCalls: 4, modelResistant: 4, modelCaught: 0,
  });
  const finding = panelsFinding(m, { page: false });
  expect(finding.caption).toContain("pooled learner share");
  expect(finding.result).toContain("target share is unavailable");
  expect(finding.result).not.toContain("0.0% of 0");
});

it("distinguishes complete implicit zero, explicit zero and missing coverage", () => {
  for (const summary of [{ counts: complete }, { counts: complete, no_call: none }, { counts: partial, no_call: none }]) {
    const m = read({}, summary);
    expect(noCallWords(joinPanels(m)[0]!)).toBe("None");
    const html = renderToStaticMarkup(createElement(PanelEvidence, { manifest: m }));
    expect(html).toContain(">None<");
    expect(html.includes("Panel coverage is incomplete")).toBe(summary.counts === partial);
  }
  expect(panelsFinding(read({}, { counts: complete }), { page: false }).caption).toContain("Both lines");
});

it("keeps known deferrals in mixed pools and distinct totals independent of panel order", () => {
  const a = joinPanels(read({}, { counts: partial }))[0]!;
  const b = joinPanels(read({}, { panel: "other", counts: partial, no_call: { resistant: 2, susceptible: 0 } }))[0]!;
  for (const rows of [[a, b], [b, a]]) {
    expect(distinctResistant(rows)).toEqual({ datasets: 1, resistant: 4 });
    expect(pool(rows)).toMatchObject({ resistant: 8, calledResistant: 4, noCallIncomplete: true, noCallResistant: 2 });
    expect(noCallWords(pool(rows))).toBe("Unavailable (reported subset: 2 resistant, 0 susceptible)");
  }
});

it("announces both exact subgroups and unexplained gaps without assuming matching members", () => {
  const m = read({}, { counts: partial, best_model_counts: { ...partial, tp: 0, fn: 2 } });
  const html = renderToStaticMarkup(createElement(PanelFigure, { rows: joinPanels(m) }));
  const option = html.match(/role="option"[^>]*>([^<]*)/)?.[1];
  expect(option).toContain("Catalog total 4 resistant");
  expect(option).toContain("Panel calls on 2 resistant");
  expect(option).toContain("learner calls 0 of 2 resistant (0.0%)");
  expect(option).toContain("No probe call: Unavailable");
  expect(option).toContain("2 resistant and 0 susceptible");
  const f = panelsFinding(m, { page: true });
  expect(f.result).not.toContain("of them");
  expect(f.caption).not.toContain("every isolate");
});

it("describes only plotted references, including exact zero counts and no references", () => {
  const empty = { n: 5, tp: 0, fn: 0, tn: 5, fp: 0 };
  const make = (counts: typeof empty) => read({}, { counts, best_model_counts: empty });
  expect(panelsFinding(make(complete), { page: false }).caption).toContain("pooled panel share");
  const m = make(empty);
  expect(panelsFinding(m, { page: false }).caption).not.toMatch(/line/i);
  const html = renderToStaticMarkup(createElement(PanelFigure, { rows: joinPanels(m) }));
  expect(html).toContain("0 of 0 resistant (share unavailable)");
  expect(html).not.toMatch(/Pooled |NaN|Infinity/);
});

it("flags a susceptible-only gap even when resistant calls reconcile", () => {
  const m = read({}, { counts: { ...complete, n: 8, tn: 4 } });
  const html = renderToStaticMarkup(createElement(PanelEvidence, { manifest: m }));
  expect(html).toContain("0 resistant and 1 susceptible");
  expect(html).not.toContain(">None<");
});
