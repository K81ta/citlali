// Exercise the actual chart factories with the same integer inputs as the reports.
const assert = require("node:assert/strict");
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { runInNewContext } = require("node:vm");

// Exercise the vendored engine's option cloning and recursive updates.
const bundle = readFileSync(join(__dirname, "../assets/echarts.min.js"), "utf8");
const engine = runInNewContext(bundle + "\necharts", { setTimeout, clearTimeout });
const chart = engine.init(null, null, { renderer: "svg", ssr: true, width: 300, height: 200 });
try {
  chart.setOption({
    animation: false,
    xAxis: {},
    yAxis: {},
    series: [{ type: "bar", data: [1, 2] }],
    textStyle: { fontSize: 15 },
  });
  const defaults = { rich: { label: { color: "blue" } } };
  Object.setPrototypeOf(chart.getModel().option.textStyle, defaults);
  chart.setOption({
    textStyle: { constructor: "ignored", ["__proto__"]: {}, rich: { label: { color: "red" } } },
  });
  const style = chart.getModel().option.textStyle;
  assert.equal(defaults.rich.label.color, "blue");
  assert.equal(style.rich.label.color, "red");
  assert.equal(style.fontSize, 15);
  assert.equal(Object.hasOwn(style, "constructor"), false);
  assert.equal(Object.hasOwn(style, "__proto__"), false);
  assert.match(chart.renderToSVGString(), /^<svg/);
} finally {
  chart.dispose();
}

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
  assert.equal(option.series[0].data[0][1], q);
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

// Both axes use the same one-based positions, including the edges of an ignored cycle.
const { grid, series, xAxis, dataZoom } = panel.option;
assert.ok(grid.every((g) => g.outerBoundsMode === "none"));
assert.equal(grid[1].height, 44);
assert.equal(xAxis[0].min, 0.5);
assert.equal(xAxis[1].max, 100.5);
assert.equal(dataZoom[0].xAxisIndex.join(","), "0,1");
assert.equal(dataZoom[0].zoomOnMouseWheel, "ctrl");
assert.equal(series[0].showSymbol, false);
assert.equal(series[0].markArea.data[0][0].xAxis, 0.5);
assert.equal(series[0].markArea.data[0][1].xAxis, 1.5);
assert.equal(series[0].markLine.label.formatter, "1 bp ignored");
assert.equal(series[1].step, "middle");
assert.equal(series[1].yAxisIndex, 1);
const [comparison] = profiles(
  [{ rows, other: rows, names: ["A", "B"] }],
  "Cycle",
  "Methylation",
  "Calls",
  true,
);
assert.equal(comparison.option.series[1].name, "B");
assert.match(
  comparison.option.tooltip.formatter([{ dataIndex: 0 }]),
  /A · Methylation.*\n.*\nB · Methylation/,
);
const gap = { raw_bases: 0, phred_sum: 0 };
const one = { raw_bases: 1, phred_sum: 42 };
const isolated = rawCycles([one, one, gap, one, gap], true).series[0];
assert.equal(isolated.symbolSize(null, { dataIndex: 1 }), 0);
assert.equal(isolated.symbolSize(null, { dataIndex: 3 }), 4);
