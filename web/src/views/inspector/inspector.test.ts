// @vitest-environment happy-dom

import { act, createElement } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, describe, expect, it, vi } from "vitest";
import { fixtureFile } from "../../dev/fixtures/files";
import { parseManifest } from "../../data/validate";
import { int } from "../../data/format";
import type { CatalogRow, DatasetReport, Manifest } from "../../data/schema";
import type { Navigator } from "../../app/router";
import { ThemeProvider } from "../../theme/ThemeProvider";
import { DatasetInspector } from "./DatasetInspector";
import { LineageSection } from "./LineageSection";

Object.assign(globalThis, { IS_REACT_ACT_ENVIRONMENT: true });

const manifest = parseManifest(fixtureFile("/data/index.json"));
const row = manifest.datasets[0]!;
const earlier = { revision: 5, valid: true, reasons: [], scope: "Internal cross-validation only." };
const report = { ...(fixtureFile(`/data/datasets/${row.id}.json`) as Record<string, unknown>), evaluation: earlier };
const nav: Navigator = { route: { view: "datasets", species: null, dataset: row.id }, go: () => {}, openDataset: () => {}, closeDataset: () => {} };

let root: Root | null = null;

afterEach(() => {
  act(() => root?.unmount());
  root = null;
  document.body.innerHTML = "";
  vi.unstubAllGlobals();
});

/** Mounts the inspector over a stubbed fetch of `body`. The report cache keys
 *  on the dataset path, so each test opens a different dataset. */
const mount = async (id: string, body: unknown, current: Manifest) => {
  vi.stubGlobal("fetch", async () => new Response(JSON.stringify(body), { headers: { "Content-Type": "application/json" } }));
  const host = document.createElement("div");
  document.body.append(host);
  const r = createRoot(host);
  root = r;
  await act(async () => {
    r.render(createElement(ThemeProvider, { children: createElement(DatasetInspector, { id, manifest: current, nav: { ...nav, route: { ...nav.route, dataset: id } } }) }));
  });
  await act(async () => {
    await new Promise((done) => setTimeout(done, 0));
  });
};

/** The header's status row (the audit chip and the facts; the section pills
 *  sit below it) and, with the Method and coverage fold open, the fold. */
const readInspector = async () => {
  const fold = [...document.querySelectorAll("button")].find((b) => b.textContent === "Method and coverage");
  await act(async () => fold?.click());
  return { header: document.querySelector("header p")?.textContent ?? "", text: document.body.textContent ?? "" };
};

describe("dataset inspector audit", () => {
  it("words a report from an earlier audit revision as provisional in the header and the notice", async () => {
    const current = { ...manifest, datasets: [{ ...row, evaluation: earlier }], evaluation_revision: 7 };
    await mount(row.id, report, current);
    const text = document.body.textContent ?? "";

    expect(text).toContain("does not pass the current evaluation audit");
    expect(text).toContain("current revision is 7");
    expect(text).not.toContain("Tested within one public database only");
  });
});

describe("dataset inspector in plain words", () => {
  // The report cache keys on the dataset path, so each test opens a fixture
  // report under an id no other test uses.
  const copy = (k: number): CatalogRow => ({ ...manifest.datasets[k]!, id: `plain-words-${k}` });
  const served = (k: number, extra: Record<string, unknown> = {}) => ({ ...(fixtureFile(`/data/datasets/${manifest.datasets[k]!.id}.json`) as Record<string, unknown>), id: `plain-words-${k}`, ...extra });
  const passing = { revision: 7, valid: true, reasons: [], scope: "Internal cross-validation only." };

  it("states a passing audit in the header as text, with no chip to hover and no provisional note", async () => {
    const d = copy(0);
    await mount(d.id, served(0, { evaluation: passing }), { ...manifest, evaluation_revision: 7, datasets: [{ ...d, evaluation: passing }] });
    const header = document.querySelector("header p")!;
    expect(header.textContent).toContain("Tested within one public database only");
    expect(header.querySelector('[tabindex="0"]')).toBeNull();
    expect(document.querySelector('[role="note"]')).toBeNull();
  });

  it("lists the learner settings a report records in its Method and coverage fold", async () => {
    const d = copy(1);
    const eval_config = {
      folds: 5,
      inner_folds: 3,
      scm_max_rules: 6,
      cart_max_depth: 8,
      forest: { n_trees: 200, subsample: 0.632, max_depth: 30, min_leaf: 1 },
      gbt: { rounds: 400, learning_rate: 0.1, max_depth: 4, lambda: 1, min_child_weight: 1, colsample: 0.5, patience: 25 },
      screened_features: 4000,
      lasso_lambdas: 30,
      seed: 42,
    };
    await mount(d.id, served(1, { eval_config }), { ...manifest, datasets: [d] });
    const { text } = await readInspector();
    expect(text).toContain("Cross-validation5 outer folds; 3 inner folds for tuning");
    expect(text).toContain("Random forest200 trees, each on 63% of the isolates, depth up to 30, at least 1 per leaf");
    expect(text).toContain("Gradient boostingUp to 400 rounds at learning rate 0.1, depth up to 4, each tree on 50% of the features, stopping after 25 rounds without gain");
    expect(text).toContain("Lasso30 penalties tried on 4,000 screened features");
  });

  it("says when a report saved no learner settings", async () => {
    const d = copy(2);
    await mount(d.id, served(2), { ...manifest, datasets: [d] });
    const { text } = await readInspector();
    expect(text).toContain("Learner settingsNot saved with this report");
  });
});

describe("dataset inspector method fold", () => {
  /** The inspector's text with the Method and coverage fold open, for the
   *  dataset's fixture report with counts.k set to `k`, or removed. */
  const foldText = async (id: string, k: number | undefined): Promise<string> => {
    const raw = fixtureFile(`/data/datasets/${id}.json`) as Record<string, unknown> & { counts: Record<string, unknown> };
    const { k: _recorded, ...counts } = raw.counts;
    const served = { ...raw, counts: k === undefined ? counts : { ...counts, k } };
    vi.stubGlobal("fetch", async () => new Response(JSON.stringify(served), { headers: { "Content-Type": "application/json" } }));
    act(() => root?.unmount());
    const host = document.createElement("div");
    document.body.replaceChildren(host);
    const r = createRoot(host);
    root = r;
    await act(async () => {
      r.render(createElement(ThemeProvider, { children: createElement(DatasetInspector, { id, manifest, nav }) }));
    });
    await act(async () => {
      await new Promise((done) => setTimeout(done, 0));
    });
    const fold = [...document.querySelectorAll("button")].find((b) => b.textContent === "Method and coverage");
    act(() => fold!.click());
    return document.body.textContent ?? "";
  };

  it("gives the k its report records, and says when an older report records none", async () => {
    const recorded = manifest.datasets[4]!;
    const older = manifest.datasets[5]!;
    expect(await foldText(recorded.id, 21)).toContain("(k = 21)");
    expect(await foldText(older.id, undefined)).toContain("(k not recorded)");
  });
});

describe("dataset inspector MIC-inferred labels", () => {
  const open = async (d: CatalogRow, edit: (counts: DatasetReport["counts"]) => DatasetReport["counts"], rowEdit: (r: CatalogRow) => CatalogRow) => {
    const r = fixtureFile(`/data/datasets/${d.id}.json`) as DatasetReport;
    await mount(d.id, { ...r, counts: edit(r.counts) }, { ...manifest, datasets: [rowEdit(d)] });
    return { ...(await readInspector()), counts: edit(r.counts) };
  };

  it("counts the labels left out over the counted genomes with a label, and names the class minimum", async () => {
    const { header, text, counts } = await open(manifest.datasets[1]!, (c) => ({ ...c, labels_from_mic_excluded: 12 }), (r) => ({ ...r, labels_from_mic_excluded: 12 }));

    expect(header).toContain("12 MIC-inferred labels left out");
    expect(text).toContain(`12 of the ${int(counts.samples + 12)} counted genomes with a resistant or susceptible label`);
    expect(text).toContain("25 resistant and 25 susceptible isolates with a reported call");
    expect(text).toContain("Genomes whose label was inferred from MIC at the cohort breakpoint are left out; no learner or MIC regression trains or is scored on them.");
  });

  it("reads a report without the newer counts at the old class minimum of 25 and prints no zero for the left-out labels", async () => {
    const strip = ({ labels_from_mic_excluded: _left, min_class: _min, ...rest }: DatasetReport["counts"]) => rest;
    const stripRow = ({ labels_from_mic_excluded: _left, min_class: _min, ...rest }: CatalogRow) => rest;
    const { header, text } = await open(manifest.datasets[2]!, strip, stripRow);

    expect(header).not.toContain("MIC");
    expect(text).toContain("Class minimum25 resistant and 25 susceptible isolates with a reported call");
    expect(text.split("Not recorded in this report").length - 1).toBe(1);
    expect(text).toContain("MIC-inferred labels left outNot recorded in this report");
    expect(text).not.toContain("Labels inferred from MIC");
    expect(text).toContain("no learner or MIC regression trains or is scored on them");
  });

  it("keeps a pre-audit report's MIC-labeled samples in view", async () => {
    const legacy = ({ labels_from_mic_excluded: _left, min_class: _min, ...rest }: DatasetReport["counts"]) => ({ ...rest, labels_from_mic: 7 });
    const legacyRow = ({ labels_from_mic_excluded: _left, min_class: _min, ...rest }: CatalogRow) => ({ ...rest, labels_from_mic: 7 });
    const { header, text, counts } = await open(manifest.datasets[3]!, legacy, legacyRow);

    expect(header).toContain("7 labels inferred from MIC");
    expect(text).toContain(`Samples labeled from MIC7 of ${int(counts.samples)}`);
    expect(text).not.toContain("MIC-inferred labels left out");
    // Its samples include MIC-inferred labels, so the minimum claims no reported calls.
    expect(text).toContain("Class minimum25 resistant and 25 susceptible isolates");
    expect(text).not.toContain("isolates with a reported call");
  });
});

describe("dataset inspector final rule beside test prediction", () => {
  it("switches the SCM test prediction with the error split toggle while keeping Test model rule unverified and Final model visible", async () => {
    const withLineage = manifest.datasets.find((d) => d.best_lineage !== null)!;
    const raw = fixtureFile(`/data/datasets/${withLineage.id}.json`) as DatasetReport;
    const id = "rule-provenance-toggle";
    await mount(id, { ...raw, id }, { ...manifest, datasets: [{ ...withLineage, id }] });

    const block = () => document.querySelector("[data-rule-provenance]")?.textContent ?? "";
    expect(block()).toContain("Test predictionSet covering machine, random split:");
    expect(block()).toContain("Test model ruleUnverified.");
    expect(block()).toContain("Final model");

    const lineageBtn = [...document.querySelectorAll("button")].find((b) => b.textContent === "Errors, lineages held out")!;
    await act(async () => lineageBtn.click());
    expect(block()).toContain("Test predictionSet covering machine, lineages held out:");
    expect(block()).toContain("Test model ruleUnverified.");
    expect(block()).toContain("Final model");
  });

  it("shows Test model rule Unverified and Final model on pinned isolate tooltips when SCM is best, and omits them for other learners", async () => {
    const baseRow = manifest.datasets[0]!;
    const raw = fixtureFile(`/data/datasets/${baseRow.id}.json`) as DatasetReport;
    const speciesRaw = fixtureFile(`/data/species/${raw.species_slug}.json`) as { genomes: { id: string }[] };
    const testedId = raw.samples[0]!.id;
    const speciesOne = { ...speciesRaw, genomes: [speciesRaw.genomes.find((g) => g.id === testedId)!], leaf_order: [0], merges: [] };

    const withWinner = (winner: "scm" | "rf", slug: string): DatasetReport => ({
      ...raw,
      species_slug: slug,
      splits: raw.splits.map((s) => ({
        ...s,
        learners: s.learners.map((l) =>
          l.learner === "catalog" || l.metrics === null
            ? l
            : { ...l, metrics: { ...l.metrics, balanced_accuracy: l.learner === winner ? 0.99 : 0.7 } },
        ),
      })),
    });

    const mountLineage = async (r: DatasetReport) => {
      vi.stubGlobal("fetch", async () => new Response(JSON.stringify({ ...speciesOne, slug: r.species_slug }), { headers: { "Content-Type": "application/json" } }));
      act(() => root?.unmount());
      const host = document.createElement("div");
      document.body.replaceChildren(host);
      const mounted = createRoot(host);
      root = mounted;
      await act(async () => {
        mounted.render(createElement(ThemeProvider, { children: createElement(LineageSection, { r }) }));
      });
      await act(async () => {
        await new Promise((done) => setTimeout(done, 0));
      });
      return document.querySelector('[role="option"]')?.textContent ?? "";
    };

    const scmTip = await mountLineage(withWinner("scm", "scm-tip-species"));
    expect(scmTip).toContain("Test model rule, Unverified.");
    expect(scmTip).toContain("Final model,");
    expect(scmTip).toContain(`fitted on all ${int(raw.counts.samples)} isolates`);

    const rfTip = await mountLineage(withWinner("rf", "rf-tip-species"));
    expect(rfTip).not.toContain("Test model rule,");
    expect(rfTip).not.toContain("Final model,");
  });
});

it("shows missing summary counts without substituting zero or losing the class total", async () => {
  const id = "sparse-summary";
  const { samples, resistant } = (report as unknown as DatasetReport).counts;
  await mount(id, { ...report, id, counts: { samples, resistant } }, { ...manifest, datasets: [{ ...row, id }] });
  const { text } = await readInspector();
  expect(text).toContain(`${int(samples - resistant)} susceptible`);
  for (const label of ["Features", "Patterns", "K-mers", "Lineages"]) expect(text).toContain(`${label}Not recorded`);
  expect(text).not.toMatch(/NaN|undefined|Infinity/);
});
