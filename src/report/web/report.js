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
    const tools = div(box.querySelector(".head"), "actions");
    const toggle = button(tools, "Full range", () => {
      full = !full;
      toggle.textContent = full ? "Typical range" : "Full range";
      redraw();
    });
  }
  return {
    total,
    median,
    end: () => (full ? last : limit),
    tail: tail ? count(tail) + " beyond " + count(limit) + unit + "." : "",
  };
}
function distribution(box, name, histogram, x, y, resolved) {
  const keys = bins(histogram);
  const range = histogramWindow(box, histogram, resolved ? " bp" : " copies", draw, !!resolved);
  const { total, median } = range;
  if (resolved && total) {
    const known = sum(Object.values(resolved));
    el(
      box,
      "p",
      "note",
      count(known) + " resolved lengths and " + count(total - known) + " pair spans. " + range.tail,
    );
  }
  const show = workspace(box, name, true, resolved ? "hero" : "");
  if (!resolved && range.tail) el(box, "p", "note", range.tail);
  function draw() {
    show(() => {
      if (!total) return [];
      const end = range.end();
      const data = keys.filter((k) => k <= end).map((k) => [k, histogram[k] || 0]);
      const series = bars(y, data);
      if (resolved) {
        series.markLine = marker(median, "Median " + count(median) + " bp");
        if (median > end * 0.7)
          Object.assign(series.markLine.label, { align: "right", padding: [0, 6, 0, 0] });
      } else if (data.length <= 8) {
        series.label = {
          show: true,
          position: "top",
          formatter: (p) => count(p.value[1]),
          ...text("ink-secondary"),
        };
      }
      const option = plot({
        x,
        min: 0.5,
        max: end + 0.5,
        y: axis(y, undefined, true),
        series: [series],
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
            (resolved ? "\nResolved  " + count(known) + "    Pair spans  " + count(v - known) : "")
          );
        },
      });
      if (resolved) option.xAxis.splitNumber = 8;
      return [{ option }];
    });
  }
  draw();
}
function mappingCharts(mapping, molecules) {
  const grid = byId("mapping-plots");
  const unit = mapping.single_end ? "Reads" : "Pairs";
  const box = figure(grid, "Mapping quality");
  workspace(
    box,
    "mapq",
    false,
  )(() => {
    if (!mapping.mapped) return [];
    const option = plot({
      min: -1,
      max: 61,
      x: "MAPQ",
      y: axis(unit, undefined, true),
      zoom: false,
      series: [
        {
          ...bars(
            unit,
            mapping.fragment_mapq.map((v, i) => [i, v]),
          ),
          barWidth: 5,
        },
      ],
      tip: (i) =>
        "MAPQ  " +
        i +
        "\n" +
        unit +
        "  " +
        count(mapping.fragment_mapq[i]) +
        " / " +
        count(mapping.mapped) +
        "  ·  " +
        percent(mapping.fragment_mapq[i], mapping.mapped),
    });
    option.xAxis.axisTick.customValues = option.xAxis.axisLabel.customValues = [
      0, 10, 20, 30, 40, 50, 60,
    ];
    return [{ option }];
  });
  if (molecules?.class_size_histogram) {
    const copies = figure(grid, "Copies per molecule");
    distribution(
      copies,
      "copies",
      molecules.class_size_histogram,
      mapping.single_end ? "Reads per molecule" : "Read pairs per molecule",
      "Molecules",
    );
    el(
      copies,
      "p",
      "note",
      count(molecules.eligible_fragments) +
        " eligible fragments · " +
        count(molecules.groups) +
        " molecules",
    );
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
  const rows = mates.map((m) =>
    m.raw_bases.map((raw_bases, i) => ({
      raw_bases,
      bases: m.bases[i],
      phred_sum: m.phred_sum[i],
    })),
  );
  el(parent, "p", "note", "Raw reads before trimming.");
  const grid = div(parent, "pair");
  const combined = (title, name, seriesFor, x, y, tip, max, min = 0) => {
    workspace(
      figure(grid, title),
      name,
    )(() => {
      if (!max) return [];
      const series = mates.map((m, j) =>
        line("R" + (j + 1), seriesFor(m, j), j ? "rust" : "blue", j ? 1.5 : 2),
      );
      return [{ option: plot({ min, max, x, y: y(), series, legend: mates.length > 1, tip }) }];
    });
  };
  const quality = rows.map((rs) =>
    rs.map((r, i) => [i + 1, r.raw_bases ? r.phred_sum / r.raw_bases : null]),
  );
  const length = maximum(rows.map((r) => r.length));
  combined(
    "Mean base quality",
    "phred",
    (_, j) => quality[j],
    "Cycle",
    () => {
      const peak = maximum(quality.map((s) => maximum(s.map((d) => d[1]))));
      return phredAxis(peak);
    },
    (i) =>
      "Cycle  " +
      (i + 1) +
      "\n" +
      quality
        .map(
          (s, j) =>
            "R" +
            (j + 1) +
            "  " +
            (s[i]?.[1]?.toFixed(2) ?? "–") +
            "  ·  " +
            count(rows[j][i]?.raw_bases ?? 0) +
            " bases",
        )
        .join("\n"),
    length ? length + 0.5 : 0,
    0.5,
  );
  const totals = mates.map((m) => sum(m.gc_percent));
  combined(
    "GC content of reads",
    "read-gc",
    (m) => gcCurve(m.gc_percent).map((n, i) => [i, n]),
    "GC content (%)",
    () => axis("", undefined, true),
    (i) =>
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
    sum(totals) ? 100 : 0,
  );
  el(
    grid.lastElementChild,
    "p",
    "note",
    "Hover for exact counts on the smoothed curves. " +
      mates.map((m, j) => count(m.no_canonical_bases) + " reads in R" + (j + 1)).join(" and ") +
      " had no A, C, G or T.",
  );
  workspace(
    figure(parent, "Base composition"),
    "bases",
  )(() => rawPanels(rows, false, "Cycle", "Base composition"));
}
function renderReport() {
  const { mapping_summary: m, execution_summary: e } = report;
  mappingCharts(m, e.molecule_summary);
  distribution(
    byId("length"),
    "fragment-length",
    m.insert_sizes,
    "Fragment length (bp)",
    "Fragments",
    m.fragment_lengths.histogram,
  );
  readCharts(m.read_qc);
  if (typeof renderAssay === "function") renderAssay(m, e);
}
