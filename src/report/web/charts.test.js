// Exercise the actual chart factories with the same integer inputs as the reports.
const assert = require("node:assert/strict");
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { runInNewContext } = require("node:vm");
const source = ["common", "charts", "report", "strands"]
  .map((name) => readFileSync(join(__dirname, name + ".js"), "utf8"))
  .join("\n");
const { rawCycles, gcCurve, profiles, histogramStats, sum } = runInNewContext(
  source + "\n({rawCycles, gcCurve, profiles, histogramStats, sum})",
  {
    ResizeObserver: class {},
    document: { getElementById: () => ({ textContent: "{}" }) },
    getComputedStyle: () => ({ getPropertyValue: () => "" }),
  },
);
for (const q of [0, 42, 50, 53, 93]) {
  const option = rawCycles([{ raw_bases: 2, phred_sum: 2 * q }], true);
  assert.equal(option.series[0].data[0], q);
  assert.ok(option.yAxis.max >= Math.max(42, q));
}
for (const length of [75, 100, 150, 151]) {
  const bins = Array(101).fill(0);
  for (let g = 0; g <= length; g++) bins[Math.round((100 * g) / length)]++;
  const curve = gcCurve(bins);
  assert.equal(sum(curve), length + 1);
  // A uniform distribution should have no alternating high/low bins.
  for (let i = 6; i < 95; i++) assert.ok(Math.abs(curve[i] - curve[i - 1]) < 0.1);
}
const rows = Array.from({ length: 100 }, (_, i) => ({ n: i === 0 ? 1000 : 5, total: 1000 }));
const [panel] = profiles([{ rows, ignore: 1 }], "Cycle", "Methylation", "Calls", true);
assert.ok(panel.scale(1, 100).axes[0].max < 2);
assert.match(panel.scale(1, 100).note, /100.00%/);
assert.equal(panel.scale(2, 100).note, "");
assert.equal(profiles([{ rows: [] }], "Cycle", "Clipping", "Eligible", false).length, 0);

const depth = histogramStats({ 1: 1, 30: 500, 7800: 1 });
assert.equal(depth.limit, 30);
assert.equal(depth.tail, 1);
assert.equal(depth.last, 7800);
assert.equal(histogramStats({ 100: 1, 101: 1 }, true).median, 100.5);
