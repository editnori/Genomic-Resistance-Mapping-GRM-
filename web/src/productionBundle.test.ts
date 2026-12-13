// Use Vite's production config and synthetic modules. No report, dev server or dist writes.
import { resolve } from "node:path";
import { build, normalizePath } from "vite";
import { expect, it } from "vitest";

function probe(source: string, lazy: boolean) {
  const entry = normalizePath(resolve("src/fixture-probe.ts"));
  const record = normalizePath(resolve("src", source));
  return build({
    logLevel: "silent",
    build: { write: false, rolldownOptions: { input: entry } },
    plugins: [{
      name: "synthetic-record",
      enforce: "pre",
      resolveId(id) {
        if (id === entry) return entry;
        if (id === "probe-record") return record;
      },
      load(id) {
        if (id === entry) return lazy ? 'void import("probe-record")' : 'import "probe-record"';
        if (id === record) return 'console.log("synthetic example")';
      },
    }],
  });
}

it("builds an ordinary module in the production configuration", async () => {
  await probe("views/overview.ts", false);
});

it.each(["dev/fixtures/probe.ts", "views/isolate/probe.ts"])("rejects %s even when inlined or lazy", async (source) => {
  for (const lazy of [false, true]) {
    await expect(probe(source, lazy)).rejects.toThrow("Example module in production bundle");
  }
});
