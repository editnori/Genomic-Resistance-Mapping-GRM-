// Use Vite's production config and synthetic modules. No report, dev server or dist writes.
import { resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { build, normalizePath } from "vite";
import { expect, it } from "vitest";

const SRC_DIR = fileURLToPath(new URL(".", import.meta.url));
const WEB_ROOT = fileURLToPath(new URL("..", import.meta.url));

function probe(source: string, lazy: boolean) {
  const entry = normalizePath(resolve(SRC_DIR, "fixture-probe.ts"));
  const record = normalizePath(resolve(SRC_DIR, source));
  return build({
    root: WEB_ROOT,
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

it("rejects dev/fixtures/probe.ts even when inlined or lazy", async () => {
  for (const lazy of [false, true]) {
    await expect(probe("dev/fixtures/probe.ts", lazy)).rejects.toThrow("Example module in production bundle");
  }
});
