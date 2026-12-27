import { createElement } from "react";
import { renderToStaticMarkup } from "react-dom/server";
import { describe, expect, it } from "vitest";
import { fixtureFile } from "../../dev/fixtures/files";
import { parseDataset, parseManifest } from "../../data/validate";
import type { DatasetReport, PanelResult } from "../../data/schema";
import { MechanismSection } from "./MechanismSection";

const manifest = parseManifest(fixtureFile("/data/index.json"));
const withPanel = manifest.datasets.find((d) => d.panels.length > 0)!;
const report = parseDataset(fixtureFile(`/data/datasets/${withPanel.id}.json`));
const render = (r: DatasetReport) => renderToStaticMarkup(createElement(MechanismSection, { r }));
const count = (html: string, text: string) => html.split(text).length - 1;

describe("simulated panel wording", () => {
  it("tells a panel without a result apart from a panel whose targets are absent", () => {
    const unavailable = render({ ...report, panels: [] });
    const absent = render({ ...report, panels: [{ ...report.panels[0]!, detected: [] }] });

    expect(unavailable).toContain(`No simulated panel result is available for ${report.antibiotic}`);
    expect(unavailable).not.toContain("No simulated panel targets");
    expect(unavailable).not.toContain("none of its targets occurs here");
    expect(absent).toContain("none of its targets occurs here");
    expect(absent).not.toContain("No simulated panel result is available");
  });
});

describe("probe assay wording", () => {
  const probe: PanelResult = {
    ...report.panels[0]!,
    id: "gc_gyra",
    name: "gyrA codons 91-95 probes",
    mirrors: "gonorrhoea ciprofloxacin genotyping",
    detected: [["mutation detected", 2, 1]],
    metrics: { ...report.panels[0]!.metrics, n: 5, tp: 2, fn: 1, tn: 1, fp: 1 },
  };

  it("states the no-call count and the isolates the metrics cover", () => {
    const html = render({ ...report, panels: [{ ...probe, no_call: { resistant: 2, susceptible: 0 } }] });
    expect(html).toContain("The probes give no call for 2 resistant and 0 susceptible isolates");
    expect(html).toContain(`sensitivity and specificity cover 5 of ${report.counts.samples} isolates`);
    expect(html).toContain("The probes flag 2 of 3 resistant isolates and 1 of 2 susceptible ones");
  });

  it("says every isolate got a call when no isolate lacks one", () => {
    const html = render({ ...report, panels: [{ ...probe, no_call: { resistant: 0, susceptible: 0 } }] });
    expect(html).toContain(`Every one of the ${report.counts.samples} isolates gets a probe call.`);
    expect(html).not.toContain("give no call");
  });

  it("keeps a panel without no-call counts free of no-call wording", () => {
    const html = render(report);
    expect(html).not.toContain("probe call");
    expect(html).not.toContain("give no call");
  });

  it("lists an unsupported assay with its reason in place of metrics", () => {
    const reason = "In E. coli, synonymous base changes in gyrA codons 83-87 and parC codons 80-84 are common.";
    const html = render({
      ...report,
      panels: [],
      unsupported_assays: [{ id: "ecoli_qrdr", name: "gyrA and parC QRDR probes", mirrors: "Quinolone resistance-determining regions", reason }],
    });
    expect(html).toContain("gyrA and parC QRDR probes");
    expect(html).toContain(`Not scored. ${reason} No sensitivity or specificity is reported for this assay.`);
    expect(html).not.toContain("No simulated panel result is available");
    expect(count(html, "Sensitivity")).toBe(count(render({ ...report, panels: [] }), "Sensitivity"));
  });
});

describe("catalog gene groups", () => {
  it("defines Counts for the rule in view, not in a hover on its header", () => {
    expect(report.catalog!.groups.length).toBeGreaterThan(0);
    const html = render(report);
    expect(html).toContain("Counts for the rule says whether the gene");
    expect(html).not.toContain('role="tooltip"');
  });

  it("lets a long class list break after each slash, keeping its text", () => {
    const group = { ...report.catalog!.groups[0]!, class: "LINCOSAMIDE/OXAZOLIDINONE/PHENICOL", subclass: "CHLORAMPHENICOL/STREPTOGRAMIN B" };
    const html = render({ ...report, catalog: { ...report.catalog!, groups: [group] } });
    expect(html).toContain("lincosamide/<wbr/>oxazolidinone/<wbr/>phenicol");
    expect(html).toContain("chloramphenicol/<wbr/>streptogramin b");
  });
});

describe("catalog baseline wording", () => {
  it("names GRM's catalog-containment rule and gives the AMRFinderPlus catalog only as its source", () => {
    const version = report.catalog!.version;
    const html = render(report);
    expect(html).toContain(`Catalog-containment rule · AMRFinderPlus catalog database ${version}`);
    expect(html).not.toContain(`>AMRFinderPlus ${version}<`);
  });
});

describe("copied panel detail and its index row", () => {
  const row = manifest.panels.find((p) => p.dataset === report.id)!;
  const { resistant, susceptible } = report.counts;
  const cells = { n: resistant + susceptible, tp: resistant, tn: susceptible, fp: 0, fn: 0 };
  const wire = (v: unknown) => JSON.parse(JSON.stringify(v));
  const absent = { sensitivity: null, specificity: null, vme: null, me: null, auroc: null, balanced_accuracy: null };
  const index = (no_call: unknown, counts?: unknown, metrics: typeof row.metrics = absent) =>
    parseManifest(wire({
      ...manifest,
      datasets: manifest.datasets.filter((d) => d.id === row.dataset).map((d) => ({ ...d, panels: [[row.panel, metrics]] })),
      panels: [{ ...row, metrics, no_call, counts }],
    }));
  const detail = (no_call: unknown, metrics?: unknown) =>
    parseDataset(wire({ ...report, catalog: null, panels: [{ id: row.panel, name: row.name, no_call, metrics }] }));

  it("reads explicit null like omission with complete cells", () => {
    expect(index(undefined, cells).panels).toHaveLength(1);
    expect(index(null, cells).panels).toHaveLength(1);
    expect(detail(null, cells).panels[0]!.no_call).toBeUndefined();
    expect(render(detail(null, cells))).toContain("Panel annotations unavailable");
    expect(render(detail(null, cells))).not.toMatch(/NaN|undefined|Every one of|give no call/);
  });

  it("keeps deferrals without cells and reports missing measurements", () => {
    const x = { resistant: 2, susceptible: 1 };
    expect(index(x, undefined, { ...absent, sensitivity: 0.375 }).panels[0]!.no_call).toEqual(x);
    const html = render(detail(x, { sensitivity: 0.375, specificity: 2, vme: null }));
    expect(html).toContain("37.5%");
    expect(html).toContain("2 resistant and 1 susceptible");
    expect(html).toContain("Exact panel counts unavailable");
    expect(html).not.toMatch(/NaN|undefined|200\.0%|none of its targets/);
    const missing = render(detail(x));
    expect(missing).toContain("Exact panel counts unavailable");
    expect(missing.split("</table>")[0]).not.toMatch(/data-verdict|0\.0%|NaN|undefined/);
  });

  it("withholds rates for a class with no calls and preserves measured zero", () => {
    const html = render(detail({ resistant, susceptible: 0 }, { sensitivity: 0.375, vme: 0.25, specificity: 0 }));
    const table = html.split("</table>")[0]!;
    expect(table).not.toMatch(/37\.5%|25\.0%/);
    expect(table).toContain("0.0%");
  });

  it("requires complete detail coverage even for a legacy index subgroup", () => {
    const subset = { ...cells, n: cells.n - 1, tp: cells.tp - 1 };
    expect(index(undefined, subset).panels[0]!.counts).toEqual(subset);
    for (const x of [undefined, null, { resistant: 0, susceptible: 0 }]) {
      expect(() => detail(x, subset)).toThrow(/does not add up/);
    }
    const x = { resistant: 1, susceptible: 0 };
    expect(index(x, subset).panels[0]!.counts).toEqual(subset);
    expect(detail(x, subset).panels[0]!.metrics).toEqual(subset);
  });

  it("rejects malformed or out-of-class deferrals in either reader", () => {
    for (const x of [{}, [], ...[-1, 0.5, 2 ** 53, resistant + 1, "1"].map((r) => ({ resistant: r, susceptible: 0 })), { resistant: 0, susceptible: susceptible + 1 }]) {
      expect(() => index(x)).toThrow(/no_call/);
      expect(() => detail(x, {})).toThrow(/no_call/);
    }
  });

  it("rejects partial, unsafe and inconsistent cells even without deferrals", () => {
    for (const c of [{ n: 1 }, { ...cells, n: 0 }, { ...cells, tp: resistant + 1, tn: susceptible - 1 },
      { ...cells, fp: -1, tn: susceptible + 1 }, { ...cells, tp: 0.5, fn: resistant - 0.5 }, { ...cells, fn: null }]) {
      expect(() => detail(null, c)).toThrow(/panels/);
      expect(() => index(undefined, c)).toThrow(/panels/);
    }
    expect(() => detail(undefined, [])).toThrow(/metrics/);
  });
});
