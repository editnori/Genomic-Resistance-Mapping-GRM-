import { createElement } from "react";
import { renderToStaticMarkup } from "react-dom/server";
import { expect, it } from "vitest";
import { AmrPeerStrip } from "./AmrPeerStrip";
import { ErrorLimitGauge, type ErrorRateInput } from "./ErrorLimitGauge";

const gauge = (vme: ErrorRateInput) =>
  renderToStaticMarkup(createElement(ErrorLimitGauge, { vme, me: { rate: null }, splitLabel: "Example" }));

it("does not give a verdict or draw a point for an invalid rate", () => {
  for (const rate of [null, NaN, Infinity, -0.01, 1.01]) {
    const html = gauge({ rate, low: 0, high: 0.01 });
    expect(html.match(/No rate/g)).toHaveLength(2);
    expect(html).not.toContain('role="img"');
  }
});

it("keeps the estimate but excludes unusable bounds from verdict, scale and accessible text", () => {
  const neutral = gauge({ rate: 0.012 });
  expect(neutral).toContain("1.2%");
  expect(neutral).toContain('data-gauge-status="no-interval"');
  for (const [low, high] of [[0.02, 0.01], [-1, 0.014], [0, 2], [NaN, 0.01], [0, Infinity], [null, 1], [0, 0.01]] as const) {
    expect(gauge({ rate: 0.012, low, high })).toBe(neutral);
  }
});

it("preserves zero, inclusive limits and comparisons before rounding", () => {
  const zero = gauge({ rate: 0, low: 0, high: 0.015 });
  expect(zero).toContain("Example 0.0%, 95% interval 0.0% to 1.5%");
  expect(zero).toContain('data-gauge-status="meets"');
  expect(gauge({ rate: 0.015, low: 0, high: 0.01501 })).toContain('data-gauge-status="open"');
  expect(gauge({ rate: 0.02, low: 0.01501, high: 1 })).toContain('data-gauge-status="misses"');
});

const strip = (value: number, peers: number[]) =>
  renderToStaticMarkup(createElement(AmrPeerStrip, { value, peers, label: "Example", poolName: "items" }));

it("counts only usable peers and requires a valid focus and three usable values", () => {
  const peers = [0, 0.1234, 1];
  const clean = strip(0, peers);
  expect(clean).toContain("Example 0.0% among 3 items; median 12.3%");
  expect(strip(0, [...peers, NaN, Infinity, -1, 2])).toBe(clean);
  expect(strip(0, [0, 1, NaN])).toBe("");
  expect(strip(-1, peers)).toBe("");
});
