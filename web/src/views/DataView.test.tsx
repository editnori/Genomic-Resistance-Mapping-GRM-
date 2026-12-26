import { renderToStaticMarkup } from "react-dom/server";
import { expect, it, vi } from "vitest";
import { fixtureFile } from "../dev/fixtures/files";
import { parseCorpus, parseManifest } from "../data/validate";
import { useCorpus } from "../data/load";
import { DataView } from "./DataView";

vi.mock("../data/load", async (original) => ({
  ...await original<typeof import("../data/load")>(),
  useCorpus: vi.fn(() => ({ status: "loading" })),
}));

const base = parseManifest(fixtureFile("/data/index.json"));
const render = (changes: Record<string, unknown> = {}) => {
  const manifest = parseManifest({ ...base, funnel: { ...base.funnel, ...changes } });
  return renderToStaticMarkup(<DataView manifest={manifest} />);
};

const pairRow = (html: string) => html.split('id="m-pairs"')[1]!.split("</tr>")[0]!;

it.each([[0, 0], [1, 0], [2, 1], [-1, 5], [0.5, 5], [null, 5], [1, "5"], [1, Infinity], [NaN, 5]])(
  "omits the bar and marks %s of %s unavailable",
  (pairs_reported, pairs) => {
    const row = pairRow(render({ pairs_reported, pairs }));
    expect(row).toContain(">Unavailable<");
    expect(row).not.toMatch(/%<|style=|NaN|Infinity/);
  },
);

it("shows a real zero without a minimum fill or a hatched border", () => {
  const html = render({ pairs: 5, pairs_labeled_from_mic: 0 });
  const row = html.split('id="m-pairs"')[1]!.split("</tr>")[1]!;
  expect(row).toContain(">0.0%<");
  expect(row).not.toContain("style=");
});

it("keeps the public reported pair share and decorative bar", () => {
  // Revision 14, docs/release-summary.md, rows for all pairs and reported pairs.
  const row = pairRow(render({ pairs_reported: 611_826, pairs: 1_063_628 }));
  expect(row).toContain(">611,826<");
  expect(row).toContain(">57.5%<");
  expect(row).toContain('aria-hidden="true"');
  expect(row).toContain("width:57.5");
});

it.each([0, -1, null])("does not invent a country share with a second count of %s", (count) => {
  const corpus = parseCorpus(fixtureFile("/data/corpus.json"));
  const data = parseCorpus({ ...corpus, countries: [["A", 0], ["B", count]] });
  vi.mocked(useCorpus).mockReturnValueOnce({ status: "ready", data });
  expect(render()).toContain("Country share unavailable.");
});

it("includes countries beyond the displayed twelve in the total", () => {
  const corpus = parseCorpus(fixtureFile("/data/corpus.json"));
  const countries = Array.from({ length: 13 }, (_, i) => [String(i), 1]);
  const data = parseCorpus({ ...corpus, countries });
  vi.mocked(useCorpus).mockReturnValueOnce({ status: "ready", data });
  expect(render()).toContain("0 supplies 7.7%");
});
