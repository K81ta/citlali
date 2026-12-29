// Keep ordinary integer histograms dense for exact zero-bin tooltips. A single
// distant outlier must never allocate an array proportional to its coordinate.
function bins(histogram) {
  const keys = Object.keys(histogram)
    .map(Number)
    .filter((k) => k >= 1)
    .sort((a, b) => a - b);
  const end = keys.at(-1) || 0;
  return end <= 10000 ? Array.from({ length: end }, (_, i) => i + 1) : keys;
}
// Compute quantiles by observation count, never by the number of distinct keys.
function histogramStats(histogram, fragment) {
  const keys = Object.keys(histogram)
    .map(Number)
    .filter((k) => k > 0 && histogram[k])
    .sort((a, b) => a - b);
  const total = sum(keys.map((k) => histogram[k]));
  function rank(n) {
    let seen = 0;
    return keys.find((k) => (seen += histogram[k]) >= n);
  }
  const median = total ? (rank(Math.ceil(total / 2)) + rank(Math.floor(total / 2) + 1)) / 2 : null;
  const last = keys.at(-1) || 0;
  const p = rank(total * 0.995) || 0;
  const step = fragment && p >= 200 ? 50 : Math.max(1, Math.ceil(niceStep(p / 15)));
  const limit = Math.min(last, Math.ceil(p / step) * step);
  const tail = sum(keys.filter((k) => k > limit).map((k) => histogram[k]));
  return { total, median, limit, last, tail };
}
function histogramWindow(box, histogram, unit, redraw, fragment = false) {
  const { total, median, limit, last, tail } = histogramStats(histogram, fragment);
  let full = false;
  if (tail) {
    const controls = div(box.querySelector(".head"), "actions tail");
    const label = el(controls, "span", "note");
    const toggle = button(controls, "Full range", () => {
      full = !full;
      mark();
      redraw();
    });
    function mark() {
      label.textContent = full
        ? "Through " + count(last) + unit
        : count(tail) + " beyond " + count(limit) + unit;
      toggle.textContent = full ? "Typical range" : "Full range";
    }
    mark();
  }
  return { total, median, end: () => (full ? last : limit) };
}
function distribution(box, name, histogram, x, y, tone, resolved) {
  const keys = bins(histogram);
  const range = histogramWindow(box, histogram, resolved ? " bp" : " copies", draw, !!resolved);
  const { total, median } = range;
  if (resolved && total) {
    const known = sum(Object.values(resolved));
    el(
      box,
      "p",
      "note",
      "Median " +
        count(median) +
        " bp · " +
        count(known) +
        " resolved physical lengths + " +
        count(total - known) +
        " eligible non-overlapping pair spans",
    );
  }
  const show = workspace(box, name);
  function draw() {
    show(() => {
      if (!total) return [];
      const end = range.end();
      const data = keys.filter((k) => k <= end).map((k) => [k, histogram[k] || 0]);
      return [
        {
          option: plot({
            x,
            max: end + 0.5,
            y: axis(y, undefined, true),
            series: [bars(y, data, tone)],
            tip: (i) => {
              const [k, v] = data[i];
              const known = resolved?.[k] || 0;
              return (
                x +
                "  " +
                count(k) +
                "\n" +
                y +
                "  " +
                count(v) +
                " / " +
                count(total) +
                "  ·  " +
                percent(v, total) +
                (resolved
                  ? "\nResolved  " + count(known) + "    Pair spans  " + count(v - known)
                  : "")
              );
            },
          }),
        },
      ];
    });
  }
  draw();
}
function mappingCharts(mapping, molecules) {
  const grid = byId("mapping-plots");
  const column = card(grid, "Placement", "wide");
  const bar = div(column, "placement");
  bar.setAttribute("data-plots", "");
  const outcomes = div(column, "outcomes");
  const tied = mapping.counts.equal_best_distinct_identity;
  const parts = [
    ["Mapped without tie", mapping.mapped - tied, "blue"],
    ["Tied for best", tied, "amber"],
    ["Unmapped", mapping.unmapped, "slate"],
  ];
  for (const [label, n, tone] of parts) {
    const group = div(outcomes);
    const p = el(group, "p");
    el(p, "i", "dot").style.background = "var(--" + tone + ")";
    el(p, "span", "", label);
    el(group, "b", "number", count(n) + " (" + percent(n, mapping.fragments, 1) + ")");
  }
  workspace(
    column,
    "placement",
    false,
  )(() => [
    {
      caption: parts.map(
        ([label, n]) => label + "   " + count(n) + " (" + percent(n, mapping.fragments, 1) + ")",
      ),
      option: {
        grid: { left: 0, right: 0, top: 0, bottom: 0 },
        xAxis: { type: "value", show: false, max: mapping.fragments || 1 },
        yAxis: { type: "category", show: false, data: ["Input"] },
        // A multiline tooltip needs more room than this narrow strip.
        tooltip: {
          trigger: "axis",
          appendTo: document.body,
          transitionDuration: 0,
          hideDelay: 0,
          backgroundColor: color("paper"),
          borderColor: color("line"),
          textStyle: { color: color("ink") },
          formatter: () => {
            const content = document.createElement("div");
            for (const [label, n] of parts)
              el(
                content,
                "div",
                "",
                label +
                  "  " +
                  count(n) +
                  " / " +
                  count(mapping.fragments) +
                  "  ·  " +
                  percent(n, mapping.fragments),
              );
            return content;
          },
        },
        series: parts.map(([label, n, tone]) => ({
          ...bars(label, [n], tone),
          stack: "input",
          barWidth: 14,
        })),
      },
    },
  ]);
  const box = card(grid, "Mapping quality", molecules?.class_size_histogram ? "" : "wide");
  el(box, "p", "", "MAPQ of mapped fragments before duplicate grouping");
  workspace(
    box,
    "mapq",
    false,
  )(() => [
    {
      option: plot({
        labels: mapping.fragment_mapq.map((_, i) => i),
        x: "MAPQ",
        y: axis("Fragments", undefined, true),
        zoom: false,
        series: [
          { ...bars("Fragments", mapping.fragment_mapq), markLine: marker("x", 20, "MAPQ 20") },
        ],
        tip: (i) =>
          "MAPQ  " +
          i +
          "\nFragments  " +
          count(mapping.fragment_mapq[i]) +
          " / " +
          count(mapping.mapped) +
          "  ·  " +
          percent(mapping.fragment_mapq[i], mapping.mapped),
      }),
    },
  ]);
  if (molecules?.class_size_histogram) {
    const copies = card(grid, "Copies per molecule");
    el(
      copies,
      "p",
      "",
      count(molecules.eligible_fragments) +
        " eligible fragments  ·  " +
        count(molecules.groups) +
        " molecules",
    );
    distribution(copies, "copies", molecules.class_size_histogram, "Copies", "Molecules", "teal");
  }
}
// Convolve a four-bin moving average with a two-bin average. The kernel
// cancels both two- and four-bin aliasing. Reflect at 0 and 100 to conserve mass.
function smoothBins(bins) {
  const weights = [1, 2, 2, 2, 1];
  return bins.map(
    (_, i) =>
      sum(
        weights.map((w, j) => {
          const k = i + j - 2;
          return w * bins[k < 0 ? -k - 1 : k >= bins.length ? 2 * bins.length - k - 1 : k];
        }),
      ) / 8,
  );
}
function gcCurve(bins) {
  return smoothBins(smoothBins(bins));
}
function readCharts(qc) {
  const parent = byId("reads");
  const mates = qc.r2 ? [qc.r1, qc.r2] : [qc.r1];
  const controls = div(parent, "controls");
  el(controls, "p", "", "Raw reads before trimming");
  const grid = div(parent, "grid");
  const quality = workspace(card(grid, "Mean quality by cycle"), "phred");
  const composition = workspace(card(grid, "Base composition by cycle"), "bases");
  const change = (index) => {
    const mate = mates[index];
    const rows = mate.raw_bases.map((raw_bases, i) => ({
      raw_bases,
      bases: mate.bases[i],
      phred_sum: mate.phred_sum[i],
    }));
    quality(() => (rows.length ? [{ option: rawCycles(rows, true) }] : []));
    composition(() => (rows.length ? [{ option: rawCycles(rows, false) }] : []));
  };
  if (qc.r2) tabs(controls, "Raw mate", ["R1", "R2"], change);
  change(0);
  const gc = card(parent, "Read GC content");
  const totals = mates.map((m) => sum(m.gc_percent));
  el(
    gc,
    "p",
    "note",
    "Smoothed curve · exact bin counts on hover  /  " +
      mates
        .map(
          (m, j) =>
            "R" +
            (j + 1) +
            "  ·  " +
            count(totals[j]) +
            " reads with A/C/G/T  ·  " +
            count(m.no_canonical_bases) +
            " without",
        )
        .join("     /     "),
  );
  workspace(
    gc,
    "read-gc",
  )(() => [
    {
      option: plot({
        labels: qc.r1.gc_percent.map((_, i) => i),
        x: "GC content (%)",
        y: axis("Reads", undefined, true),
        legend: mates.length > 1,
        series: mates.map((m, i) => line("R" + (i + 1), gcCurve(m.gc_percent), colors[i])),
        tip: (i) =>
          "GC  " +
          i +
          "%\n" +
          mates
            .map(
              (m, j) =>
                "R" +
                (j + 1) +
                "  " +
                count(m.gc_percent[i]) +
                " / " +
                count(totals[j]) +
                "  ·  " +
                percent(m.gc_percent[i], totals[j]),
            )
            .join("\n"),
      }),
    },
  ]);
}
function renderReport() {
  const { mapping_summary: m, execution_summary: e } = report;
  mappingCharts(m, e.molecule_summary);
  distribution(
    card(byId("length"), "Fragment length distribution", "tall"),
    "fragment-length",
    m.insert_sizes,
    "Fragment length (bp)",
    "Fragments",
    "blue",
    m.fragment_lengths.histogram,
  );
  readCharts(m.read_qc);
  if (typeof renderAssay === "function") renderAssay(m, e);
}
