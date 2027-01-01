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

function factories(scripts, names) {
  const source = ["common", "charts", ...scripts]
    .map((name) => readFileSync(join(__dirname, name + ".js"), "utf8"))
    .join("\n");
  return runInNewContext(source + "\n({" + names + "})", {
    ResizeObserver: class {},
    document: { getElementById: () => ({ textContent: "{}" }) },
    getComputedStyle: () => ({ getPropertyValue: () => "" }),
  });
}
const {
  axis, bars, plot, rawCycles, rawPanels, gcCurve, profiles, histogramStats, retentionOption, sum,
} = factories(
  ["report", "strands", "methylation"],
  "axis, bars, plot, rawCycles, rawPanels, gcCurve, profiles, histogramStats, retentionOption, sum",
);
const { trimAxis } = factories(["../../workflow/calibrate/report/calibrate"], "trimAxis");
for (const metric of [0, 1, 3]) {
  for (const values of [[8], [-8], [-5, 5], [11]]) {
    const y = trimAxis(values, metric);
    assert.equal(y.minInterval, 1);
    assert.ok(Number.isInteger(y.min) && Number.isInteger(y.max));
    assert.ok(y.interval === undefined || Number.isInteger(y.interval));
  }
}
assert.equal(trimAxis([8], 2).interval, 1.6);
assert.equal(trimAxis([-5, 5], 2).interval, 2.5);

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
assert.equal(depth.bins[1], 2);
const sparse = histogramStats({ 0: 100, 2: 4, 10000000000: 1 });
assert.equal(sparse.total, 5);
assert.equal(sparse.bins.join(","), "2,10000000000");
assert.equal(histogramStats({ 0: 9 }).bins.length, 0);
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

const retention = Array(20).fill(0);
retention[10] = 1;
retention[19] = 3;
const fixed = retentionOption(retention);
assert.equal(fixed.series[0].markLine.data[0].xAxis, 50);
assert.equal(fixed.series[0].markArea, undefined);
assert.match(fixed.tooltip.formatter([{ dataIndex: 10 }]), /50% to <55%.*\n.*1\nShare  25\.0000%/);
assert.match(fixed.tooltip.formatter([{ dataIndex: 19 }]), /95% to 100%/);
const filtered = retentionOption(retention, { numerator: 7, denominator: 10 }).series[0];
assert.equal(filtered.markArea.data[0][0].xAxis, 70);
assert.equal(filtered.markLine.data[1].xAxis, 70);
assert.equal(
  retentionOption(retention, { numerator: 1, denominator: 2 }).series[0].markLine.data.length,
  1,
);

const counts = (n) =>
  plot({ x: "Depth", y: axis("Count", undefined, true), series: [bars("Count", [[1, n]])] });
const large = counts(10000000);
for (const labels of [large.yAxis.axisLabel, large.xAxis.axisLabel]) {
  assert.equal(labels.formatter(-12000), "−12,000");
  assert.equal(labels.formatter(80000), "80,000");
  assert.equal(labels.formatter(10000000), "10,000,000");
}
assert.ok(large.grid.left > counts(100).grid.left);
assert.equal(large.yAxis.nameTextStyle.padding[3], -large.grid.left);
const shared = axis("Count", undefined, true);
const withScale = (n) => plot({ y: shared, series: [bars("Count", [[1, n]])] });
const first = withScale(10);
const second = withScale(10000000);
assert.ok(first.grid.left < second.grid.left);
assert.equal(shared.nameTextStyle.padding, undefined);
assert.equal(first.yAxis.nameTextStyle.padding[3], -first.grid.left);
assert.equal(second.yAxis.nameTextStyle.padding[3], -second.grid.left);

const raw = [
  [{ raw_bases: 4, bases: [1, 1, 1, 1, 0] }],
  [{ raw_bases: 4, bases: [4, 0, 0, 0, 0] }],
];
const rawLeft = raw.map((rows) => rawCycles(rows, false).grid.left);
assert.ok(rawLeft[0] < rawLeft[1]);
for (const { option } of rawPanels(raw, false, "Cycle", "Bases")) {
  assert.equal(option.grid.left, rawLeft[1]);
  assert.equal(option.yAxis.nameTextStyle.padding[3], -rawLeft[1]);
}

const negative = plot({ y: { ...axis("", 0), min: -12000 }, small: true, series: [] });
assert.equal(negative.yAxis.axisLabel.formatter(-12000), "−12,000");
assert.ok(negative.grid.left > counts(100).grid.left);
const mates = profiles(
  [{ rows }, { rows: [{ n: 1, total: 10000000 }, ...rows] }],
  "Cycle",
  "Methylation",
  "Calls",
  true,
);
for (const mate of mates) {
  assert.ok(mate.scale(2, 100).axes[1].max < 10000000);
  assert.ok(mate.option.grid.every((g) => g.left === mates[0].option.grid[0].left));
  assert.ok(mate.option.grid[0].left >= large.grid.left);
}

const hist = [69805, 6017, 896, 183, 52, 31, 14, 9, 6, 2, 3, 1, 1, 2, 1, 0, 0, 0, 0, 7];
const log = retentionOption(hist);
assert.equal(log.yAxis.type, "log");
assert.equal(log.yAxis.logBase, 10);
assert.equal(log.yAxis.max, 100000);
assert.equal(
  log.yAxis.axisLabel.customValues.map(log.yAxis.axisLabel.formatter).join(" "),
  "1 10 100 1,000 10,000 100,000",
);
assert.equal(
  log.tooltip.formatter([{ dataIndex: 15 }]),
  "Retention  75% to <80%\nMolecules  0\nShare  0%",
);
assert.match(log.tooltip.formatter([{ dataIndex: 11 }]), /Molecules  1\nShare  0\.0013%/);
const linear = retentionOption(hist, null, false);
assert.equal(linear.yAxis.type, "value");
assert.equal(linear.series[0].data[15][1], 0);
assert.equal(linear.yAxis.axisLabel.formatter(80000), "80,000");
for (const numerator of [499999, 500001]) {
  const { markLine } = retentionOption(hist, { numerator, denominator: 1000000 }).series[0];
  assert.equal(markLine.data[1].label.formatter, numerator < 500000 ? "49.9999%" : "50.0001%");
  assert.equal(markLine.label.align, numerator < 500000 ? "left" : "right");
  assert.equal(markLine.data[1].label.align, numerator < 500000 ? "right" : "left");
}

// Use the SVG renderer's transformed text bounds, including anchor and padding.
function printLabels(chart, option) {
  chart.setOption({ ...option, animation: false }, { notMerge: true });
  const svg = chart.renderToSVGString();
  const spans = chart.getZr().storage.getDisplayList().filter((item) => item.type === "tspan");
  const labels = [...svg.matchAll(/<text [^>]*>([^<]*)<\/text>/g)].map((m) => m[1]);
  assert.deepEqual(Array.from(spans, (span) => span.style.text), labels);
  const boxes = [];
  for (const span of spans) {
    const box = span.getBoundingRect().clone();
    box.applyTransform(span.transform);
    const label = span.style.text;
    const { x, y, width, height } = box;
    assert.ok(x >= 0 && x + width <= chart.getWidth(), label + " clipped horizontally");
    assert.ok(y >= 0 && y + height <= chart.getHeight(), label + " clipped vertically");
    for (const other of boxes) {
      assert.ok(
        x >= other.right || x + width <= other.x || y >= other.bottom || y + height <= other.y,
        label + " overlaps " + other.label,
      );
    }
    boxes.push({ label, x, y, right: x + width, bottom: y + height });
  }
  return boxes;
}

// Check the bundled renderer's actual bar origin and tick selection at print height.
const rendered = engine.init(null, null, { renderer: "svg", ssr: true, width: 340, height: 230 });
try {
  rendered.setOption({ ...log, animation: false });
  const svg = rendered.renderToSVGString();
  const ticks = [...svg.matchAll(/<text [^>]*text-anchor="end"[^>]*>([^<]+)<\/text>/g)];
  assert.equal(ticks.map((m) => m[1]).join(" "), "1 10 100 1,000 10,000 100,000");
  const data = rendered.getModel().getSeriesByIndex(0).getData();
  const height = (i) => Math.abs(data.getItemLayout(i).height);
  assert.equal(height(15), 0);
  assert.ok(height(11) >= 8);
  assert.ok(height(19) > height(11));

  for (const cutoff of [37.125, 80.001, 50.0001, 15, 70, 95, 100, 24.1234567]) {
    const rate = { numerator: Math.round(cutoff * 1e7), denominator: 1e9 };
    const label = cutoff + "%";
    for (const logarithmic of [true, false]) {
      const option = retentionOption(hist, rate, logarithmic, label);
      const boxes = printLabels(rendered, option);
      const markers = boxes.filter((b) => b.y < option.grid.top && b.label.endsWith("%"));
      assert.deepEqual(markers.map((b) => b.label).sort(), ["50%", label].sort());
    }
  }
  for (const max of [10000, 1000000]) {
    const option = plot({
      x: "Depth (×)",
      max,
      y: axis("CpG cytosines", undefined, true),
      series: [bars("CpG cytosines", [[1, 30], [2, 5], [max, 2]])],
    });
    // Keep the endpoint visible even when automatic tick thinning would hide it.
    option.xAxis.interval = max / 4;
    const boxes = printLabels(rendered, option);
    assert.ok(boxes.some((b) => b.label === max.toLocaleString("en-US")));
  }
} finally {
  rendered.dispose();
}
