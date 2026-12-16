// @vitest-environment happy-dom
import { act, createElement } from "react";
import { createRoot, type Root } from "react-dom/client";
import { renderToStaticMarkup } from "react-dom/server";
import { afterEach, describe, expect, it, vi } from "vitest";
import { fixtureFile } from "../dev/fixtures/files";
import { parseManifest } from "../data/validate";
import type { CatalogRow, Manifest } from "../data/schema";
import { FINDINGS, catalogFinding, lineageFinding, micFinding, panelsFinding } from "../views/findings";
import { PresentMode } from "./PresentMode";
import { ruleDataset } from "./figures";
import { primerSteps } from "../views/primer";

Object.assign(globalThis, { IS_REACT_ACT_ENVIRONMENT: true });
const base = parseManifest(fixtureFile("/data/index.json"));
/** Title, the primer's steps, the findings, the rule: one slide each. */
const DECK = 1 + primerSteps(base).length + FINDINGS.length + 1;
const row = (id: string, overrides: Partial<CatalogRow>): CatalogRow => ({ ...base.datasets[0]!, id, antibiotic: id, ...overrides });
const figure = (finding: ReturnType<typeof catalogFinding>) => {
  const node = typeof finding.figure === "function" ? finding.figure({}) : finding.figure;
  const el = document.createElement("div");
  el.innerHTML = renderToStaticMarkup(node);
  return el;
};

describe("shared distribution figures", () => {
  it("draws every MIC dataset, including zero, and omits missing measurements", () => {
    const m = { ...base, datasets: [row("zero", { mic_essential_agreement: 0 }), ...Array.from({ length: 31 }, (_, k) => row(`d${k}`, { mic_essential_agreement: (60 + k) / 100 })), row("missing", { mic_essential_agreement: null })] };
    const f = micFinding(m, { page: false });
    const html = figure(f);
    expect(html.querySelector('[role="listbox"]')?.getAttribute("aria-label")).toContain("32 datasets");
    expect(html.querySelectorAll("svg circle[data-dataset]")).toHaveLength(32);
    expect(f.result).toContain("1 of 32 datasets");
    expect(f.caption).toContain("out of fold");
  });

  it("draws paired datasets and labels their paired medians", () => {
    const m = { ...base, datasets: [row("a", { best_random: 0.9, best_lineage: 0.8 }), row("b", { best_random: 0.8, best_lineage: 0.78 }), row("unpaired", { best_random: 0.1, best_lineage: null })] };
    const f = lineageFinding(m, { page: false });
    expect(figure(f).querySelectorAll("svg circle[data-dataset]")).toHaveLength(2);
    expect(f.caption).toContain("85.0% random, 79.0% lineage");
  });

  it("shows catalog region totals and explicit near-uniform thresholds", () => {
    const f = catalogFinding(base, { page: false });
    const eligible = base.datasets.filter((d) => d.catalog !== null && d.best_lineage !== null);
    const html = figure(f);
    expect(html.querySelectorAll("svg g[data-dataset]")).toHaveLength(eligible.length);
    expect(f.result).toContain("within 2 points or ahead");
    expect(html.textContent).toContain("≥90% of susceptible isolates resistant (specificity ≤10%)");
    expect(html.textContent).toContain("≥90% of resistant isolates susceptible (sensitivity ≤10%)");
  });

  it("draws every lead-panel dataset without changing its selection", () => {
    const panel = base.panels.find((p) => p.panel === "carbapenemase")!;
    const m: Manifest = { ...base, panels: Array.from({ length: 15 }, (_, k) => ({ ...panel, dataset: `p${k}`, antibiotic: `drug${k}` })) };
    const f = panelsFinding(m, { page: false });
    expect(figure(f).querySelectorAll("svg g[data-dataset]")).toHaveLength(15);
    expect(f.caption).toContain("one of 15 datasets");
  });

  it("keeps the rule showcase's random-score ranking and isolate-count tiebreak", () => {
    const candidates = base.datasets.flatMap((row) => {
      const ba = row.learners.find((l) => l.learner === "scm")?.random?.balanced_accuracy;
      return ba == null || row.scm_rules.length === 0 ? [] : [{ id: row.id, ba, n: row.n }];
    });
    const expected = candidates.sort((a, b) => b.ba - a.ba || b.n - a.n)[0];
    expect(ruleDataset(base)?.row.id).toBe(expected?.id);
    expect(ruleDataset({ ...base, datasets: [] })).toBeNull();
  });
});

let root: Root | null = null;
afterEach(() => {
  act(() => root?.unmount());
  root = null;
  document.body.innerHTML = "";
  vi.unstubAllGlobals();
});

/** matchMedia that answers the reduced-motion query as given. */
const motion = (reduced: boolean) =>
  vi.stubGlobal("matchMedia", (query: string) => ({
    matches: reduced && query.includes("prefers-reduced-motion"),
    media: query,
    addEventListener: () => {},
    removeEventListener: () => {},
  }));

const open = async (manifest: Manifest = base, file: (path: string) => unknown = fixtureFile) => {
  vi.stubGlobal("fetch", async (path: string) => new Response(JSON.stringify(file(path))));
  const host = document.createElement("div");
  document.body.append(host);
  root = createRoot(host);
  const onClose = vi.fn();
  await act(async () => root!.render(createElement(PresentMode, { manifest, onClose })));
  const dialog = document.querySelector<HTMLDialogElement>("dialog")!;
  const status = () => dialog.querySelector('[role="status"]')?.textContent ?? "";
  const next = [...dialog.querySelectorAll("button")].find((b) => b.textContent === "Next")!;
  const right = () => act(async () => next.dispatchEvent(new KeyboardEvent("keydown", { key: "ArrowRight", bubbles: true })));
  return { dialog, status, right, onClose };
};

it("opens the deck on its title slide, then the primer, then the finding slides, with a named outline and no deck chooser", async () => {
  motion(true);
  const { dialog, status, right, onClose } = await open();
  const titles = ["Genomic Resistance Mapping", ...primerSteps(base).map((s) => s.title), ...FINDINGS.map((f) => f(base, { page: false }).title), "One rule a person can read"];
  expect(titles).toHaveLength(DECK);
  expect(dialog.textContent).not.toContain("Choose a deck");
  const selector = dialog.querySelector<HTMLButtonElement>('footer [role="combobox"]')!;
  expect(selector.getAttribute("aria-label")).toBe("Go to slide: 1 · Genomic Resistance Mapping");
  await act(async () => selector.click());
  expect([...document.querySelectorAll('[role="option"]')].map((o) => o.textContent)).toEqual(titles.map((t, i) => `${i + 1} · ${t}`));
  await act(async () => selector.dispatchEvent(new KeyboardEvent("keydown", { key: "Escape", bubbles: true })));
  // With reduced motion every beat is already in, so each arrow moves a slide.
  for (let i = 1; i < titles.length; i++) {
    expect(status()).toContain(`Slide ${i} of ${titles.length}`);
    await right();
  }
  expect(status()).toContain(`Slide ${titles.length} of ${titles.length}: One rule a person can read`);
  // The slide control keeps its own arrow keys.
  act(() => selector.dispatchEvent(new KeyboardEvent("keydown", { key: "ArrowLeft", bubbles: true })));
  expect(status()).toContain(`Slide ${titles.length} of ${titles.length}`);
  act(() => dialog.dispatchEvent(new Event("cancel", { cancelable: true })));
  expect(onClose).toHaveBeenCalledOnce();
});

it("completes a slide's staged beats before the next arrow moves on", async () => {
  motion(false);
  const { status, right } = await open();
  await right();
  // The title slide was still revealing: the first arrow lands its beats.
  expect(status()).toContain(`Slide 1 of ${DECK}`);
  await right();
  expect(status()).toContain(`Slide 2 of ${DECK}`);
});

it("moves only from its own controls: a click on a slide or its caption does nothing", async () => {
  motion(true);
  const { dialog, status, right } = await open();
  await right();
  expect(status()).toContain(`Slide 2 of ${DECK}`);
  const main = dialog.querySelector("main")!;
  await act(async () => main.querySelector("[data-caption]")!.dispatchEvent(new MouseEvent("click", { bubbles: true })));
  await act(async () => main.dispatchEvent(new MouseEvent("click", { bubbles: true })));
  expect(status()).toContain(`Slide 2 of ${DECK}`);
});

it("states the report's scope on the title slide as plain words, with no chip to hover", async () => {
  motion(true);
  // The fixture's rows carry no audit, so they read as provisional.
  const { dialog } = await open();
  const title = dialog.querySelector("main section")!;
  expect(title.querySelector("strong")?.textContent).toBe("Provisional metrics");
  expect(title.querySelector('[tabindex="0"]')).toBeNull();
  act(() => root?.unmount());
  document.body.innerHTML = "";
  const passing: Manifest = { ...base, evaluation_revision: 7, datasets: base.datasets.map((d) => ({ ...d, evaluation: { revision: 7, valid: true, reasons: [] } })) };
  const again = await open(passing);
  expect(again.dialog.querySelector("main section")?.textContent).toContain("Tested within one public database only");
});

it("shows the rule's sequence inline, never in a second dialog", async () => {
  motion(true);
  const { dialog, status } = await open();
  await act(async () => dialog.querySelector("main")!.dispatchEvent(new KeyboardEvent("keydown", { key: "End", bubbles: true })));
  expect(status()).toContain(`Slide ${DECK} of ${DECK}: One rule a person can read`);
  expect(document.querySelectorAll("dialog")).toHaveLength(1);
  expect([...dialog.querySelectorAll("button")].map((b) => b.textContent)).not.toContain("Show sequence");
  const pick = ruleDataset(base)!;
  const report = fixtureFile(`/data/datasets/${pick.row.id}.json`) as { features: { feature: number; locus: { context: string } | null }[]; models: { scm: { rules: { feature: number }[] } } };
  const context = report.features.find((f) => f.feature === report.models.scm.rules[0]!.feature)?.locus?.context ?? "";
  expect(dialog.querySelector("main section .seq") !== null).toBe(context !== "");
});

/** Gives every element the same laid-out box, as a browser would at one
 *  size: happy-dom lays nothing out. `tall` makes the rule slide's figure,
 *  in the deck's one-page copy of that slide, three times the slide's
 *  height; every other copy reads as unlaid, so it fits. */
const layout = ({ height, tall = false }: { height: number; tall?: boolean }) => {
  const define = (key: string, get: (this: HTMLElement) => number) => Object.defineProperty(HTMLElement.prototype, key, { configurable: true, get });
  define("clientHeight", () => height);
  define("clientWidth", () => 600);
  define("offsetHeight", () => 40);
  const rect = Element.prototype.getBoundingClientRect;
  const box = (top: number, h: number) => ({ x: 0, y: top, top, left: 0, right: 600, bottom: top + h, width: 600, height: h, toJSON: () => ({}) }) as DOMRect;
  Element.prototype.getBoundingClientRect = function (this: Element) {
    const copy = this.closest('[data-slide-measure="rule"]');
    if (!tall || copy === null) return rect.call(this);
    if (this === copy.firstElementChild) return box(0, height);
    if (this.parentElement?.hasAttribute("data-measure-slot") === true) return box(0, height * 3);
    return rect.call(this);
  };
  return () => {
    ["clientHeight", "clientWidth", "offsetHeight"].forEach((key) => delete (HTMLElement.prototype as unknown as Record<string, unknown>)[key]);
    Element.prototype.getBoundingClientRect = rect;
  };
};

describe("continuation slides", () => {
  // At 300px the panel figure takes two slides, and so does the outside-study
  // figure, which cannot draw both populations at its smallest plot. The
  // input comparison measures its rows, 40px each here, so its 13 rows go 2
  // to a page in the 116px left: seven slides. Eight more slides in the deck.
  const SPLIT = DECK + 1 + 1 + 6;
  let restore: (() => void) | null = null;
  afterEach(() => {
    restore?.();
    restore = null;
  });

  it("continues a dense panel figure onto further slides that repeat its caption, with every row reachable", async () => {
    motion(true);
    restore = layout({ height: 300 });
    const panel = base.panels.find((p) => p.panel === "carbapenemase")!;
    const m: Manifest = { ...base, panels: Array.from({ length: 15 }, (_, k) => ({ ...panel, dataset: `p${k}`, antibiotic: `drug${k}` })) };
    vi.stubGlobal("fetch", async (path: string) => new Response(JSON.stringify(fixtureFile(path))));
    const host = document.createElement("div");
    document.body.append(host);
    root = createRoot(host);
    await act(async () => root!.render(createElement(PresentMode, { manifest: m, onClose: () => {} })));
    const dialog = document.querySelector<HTMLDialogElement>("dialog")!;
    const status = () => dialog.querySelector('[role="status"]')?.textContent ?? "";
    // 300px leaves 202px for rows; 15 rows at 18px need 270, so they split
    // into pages of at most 9 rows: two pages of 8 and 7.
    const caption = panelsFinding(m, { page: false }).caption;
    const seen: string[] = [];
    // The slide before the panel figure's first page: the title, the
    // primer steps, then the findings ahead of it.
    const panelAt = 1 + primerSteps(m).length + FINDINGS.findIndex((f) => f(m, { page: false }).id === "panels");
    for (const [page, first, last] of [
      [1, 1, 8],
      [2, 9, 15],
    ] as const) {
      const n = panelAt + page;
      while (!status().startsWith(`Slide ${n} `)) await act(async () => dialog.querySelector("main")!.dispatchEvent(new KeyboardEvent("keydown", { key: "ArrowRight", bubbles: true })));
      expect(status()).toBe(`Slide ${n} of ${SPLIT}: Simulated PCR panels (${page} of 2)`);
      const section = dialog.querySelector("main section")!;
      const ids = [...section.querySelectorAll("[data-dataset]")].map((g) => g.getAttribute("data-dataset")!);
      expect(ids).toHaveLength(last - first + 1);
      seen.push(...ids);
      expect(section.querySelector("[data-continued]")?.textContent).toBe(`Datasets ${first}–${last} of 15`);
      expect(section.querySelector("[data-caption]")?.textContent).toBe(caption);
    }
    expect(seen.sort()).toEqual(Array.from({ length: 15 }, (_, k) => `p${k}`).sort());
    const selector = dialog.querySelector<HTMLButtonElement>('footer [role="combobox"]')!;
    await act(async () => selector.click());
    // The outline's options, not the open chart's keyboard option.
    const labels = [...document.querySelectorAll('[role="option"]')].map((o) => o.textContent ?? "").filter((t) => /^\d+ · /.test(t));
    expect(labels).toContain(`${panelAt + 1} · Simulated PCR panels (1 of 2)`);
    expect(labels).toContain(`${panelAt + 2} · Simulated PCR panels (2 of 2)`);
    expect(labels).toHaveLength(SPLIT);
    expect(labels.filter((t) => t.includes("New studies"))).toEqual([expect.stringContaining("(1 of 2)"), expect.stringContaining("(2 of 2)")]);
    expect(labels.filter((t) => t.includes("Input settings"))).toEqual([1, 2, 3, 4, 5, 6, 7].map((k) => expect.stringContaining(`(${k} of 7)`)));
  });

  it("says on the rule slide what a list of families is, which gene groups GRM's known-gene rule for the drug uses, how many features tie the rule, and how far a rule outside a gene lies from the nearest one", async () => {
    motion(true);
    restore = layout({ height: 2000 });
    // The synthetic fixture's showcase report under a new id, so the deck
    // fetches it afresh, with its first rule's card, its gene-group rows and
    // its ties set by hand, and a score that keeps it the showcase.
    const pick = ruleDataset(base)!;
    type Card = { feature: number; catalog_families: string[]; locus: { gene: string | null; product: string | null; codons: [number, number] | null; nearest: [string, number] | null } | null };
    type Raw = { id: string; features: Card[]; models: { scm: { rules: { feature: number; presence: boolean }[]; steps: { n_equivalent: number }[] } }; catalog: { groups: unknown[] } | null };
    const group = (name: string, counts: boolean) => ({ group: name, class: "BETA-LACTAM", subclass: "CARBAPENEM", n_resistant: 1, n_susceptible: 1, counts_for_rule: counts });
    const slide = async (id: string, ties: number, change: (card: Card) => void = (card) => (card.catalog_families = ["blaNDM", "ble"])) => {
      const raw = structuredClone(fixtureFile(`/data/datasets/${pick.row.id}.json`)) as Raw;
      raw.id = id;
      change(raw.features.find((f) => f.feature === raw.models.scm.rules[0]!.feature)!);
      raw.models.scm.steps[0]!.n_equivalent = ties;
      raw.catalog = { ...(raw.catalog ?? { version: "2026-08-14.1", rule: [["S:CARBAPENEM"]], metrics: pick.row.catalog }), groups: [group("blaNDM", true), group("ble", false)] } as Raw["catalog"];
      const learners = pick.row.learners.map((l) => (l.learner === "scm" && l.random !== null ? { ...l, random: { ...l.random, balanced_accuracy: 0.9999 } } : l));
      const manifest = { ...base, datasets: [...base.datasets, { ...pick.row, id, learners }] };
      expect(ruleDataset(manifest)!.row.id).toBe(id);
      const { dialog } = await open(manifest, (p) => (p === `/data/datasets/${id}.json` ? raw : fixtureFile(p)));
      await act(async () => dialog.querySelector("main")!.dispatchEvent(new KeyboardEvent("keydown", { key: "End", bubbles: true })));
      await act(async () => {});
      return dialog.querySelector("main section")?.textContent ?? "";
    };
    const tied = await slide("rule-words-tied", 3);
    expect(tied).toContain(
      "Known-gene catalog families blaNDM, ble. Not a list of genes an isolate carries: one k-mer pattern matches all of these families. Of the gene groups GRM found in these genomes, its known-gene rule for this drug uses blaNDM but not ble.",
    );
    expect(tied).toContain("This rule is one of 4 features that separate these isolates equally well.");
    act(() => root?.unmount());
    root = null;
    document.body.innerHTML = "";
    const untied = await slide("rule-words-untied", 0);
    expect(untied).toContain("Known-gene catalog families blaNDM, ble.");
    expect(untied).not.toContain("equally well");
    expect(untied).toContain("of k-mers matching 2 catalog families (blaNDM, ble)");
    act(() => root?.unmount());
    root = null;
    document.body.innerHTML = "";
    // A first rule whose k-mers lie in no protein-coding gene: the heading words it as the index and the
    // inspector do, by the distance from the nearest one, and never as the bare name of that gene.
    const outside = await slide("rule-words-outside", 0, (card) => {
      card.catalog_families = [];
      expect(card.locus).not.toBeNull();
      Object.assign(card.locus!, { gene: "mgrB", codons: null, nearest: ["mgrB", -46] });
    });
    expect(outside).toMatch(/(Presence|Absence) of k-mers 46 bp from the nearest annotated protein-coding gene, mgrB/);
    expect(outside).not.toMatch(/(Presence|Absence) of mgrB/);
    expect(outside).toContain("outside protein-coding genes, 46 bp from mgrB");
    expect(outside).toContain("Final model, rule 1 of");
    expect(outside).toContain("Test model rule: Unverified");
  });

  it("moves the rule's sequence onto its own slide only when the two do not fit together", async () => {
    motion(true);
    restore = layout({ height: 300, tall: true });
    const pick = ruleDataset(base)!;
    const report = fixtureFile(`/data/datasets/${pick.row.id}.json`) as { features: { feature: number; locus: { context: string } | null }[]; models: { scm: { rules: { feature: number }[] } } };
    const context = report.features.find((f) => f.feature === report.models.scm.rules[0]!.feature)?.locus?.context ?? "";
    const { dialog, status } = await open();
    await act(async () => dialog.querySelector("main")!.dispatchEvent(new KeyboardEvent("keydown", { key: "End", bubbles: true })));
    if (context === "") {
      expect(status()).toContain(`Slide ${SPLIT - 1} of ${SPLIT - 1}: One rule a person can read`);
      return;
    }
    expect(status()).toBe(`Slide ${SPLIT} of ${SPLIT}: One rule a person can read (2 of 2)`);
    expect(dialog.querySelector("main section .seq")).not.toBeNull();
    expect(dialog.querySelector("main section")?.textContent).not.toContain("Resistant isolates carrying it");
    // The rule keeps its caption on both pages: on page 2 it is there, heard,
    // and read after the slide's title, as on page 1.
    const captionOf = () => {
      const section = dialog.querySelector("main section")!;
      const caption = section.querySelector("[data-caption]");
      return {
        text: caption?.textContent ?? "",
        heard: caption !== null && caption.closest('[aria-hidden="true"], [inert]') === null,
        after: caption !== null && (section.querySelector("h2")!.compareDocumentPosition(caption) & Node.DOCUMENT_POSITION_FOLLOWING) !== 0,
      };
    };
    const page2 = captionOf();
    expect(page2.text).toContain("This learner writes short yes-or-no rules.");
    expect(page2).toEqual({ text: page2.text, heard: true, after: true });
    await act(async () => dialog.querySelector("main")!.dispatchEvent(new KeyboardEvent("keydown", { key: "ArrowLeft", bubbles: true })));
    expect(status()).toBe(`Slide ${SPLIT - 1} of ${SPLIT}: One rule a person can read (1 of 2)`);
    expect(dialog.querySelector("main section .seq")).toBeNull();
    expect(dialog.querySelector("main section")?.textContent).toContain("Resistant isolates carrying it");
    expect(dialog.querySelector("main section")?.textContent).toContain("The rule's sequence follows on the next slide.");
    expect(captionOf()).toEqual(page2);
  });
});
