function coveragePlot(details) {
  const hist = details.site_depth_histogram;
  let view = 0;
  const range = histogramWindow(byId("depth"), hist, "×", () => draw(view));
  const keys = range.bins;
  const denominator = 2 * details.cpg_coverage.reference_cpgs;
  let running = 0;
  const covered = new Array(keys.length);
  for (let i = keys.length - 1; i >= 0; i--) {
    running += hist[keys[i]] || 0;
    covered[i] = running;
  }
  const show = workspace(byId("depth"), "cpg-depth");
  const draw = (cumulative) =>
    show(() => {
      view = cumulative;
      if (!range.total) return [];
      const end = range.end();
      const data = [];
      for (const [i, k] of keys.entries()) {
        if (k > end) break;
        data.push([k, cumulative ? ratio(covered[i], denominator) : hist[k] || 0]);
      }
      return [
        {
          caption: [cumulative ? "Reference CpG cytosines covered at or above depth" : "CpG depth"],
          option: plot({
            min: 0.5,
            max: end + 0.5,
            x: "Depth (×)",
            y: cumulative
              ? percentAxis(Math.min(100, 5 * niceStep(ratio(covered[0], denominator) / 5)))
              : axis("CpG cytosines", undefined, true),
            series: [
              cumulative
                ? {
                    ...line("Coverage", data),
                    step: "middle",
                  }
                : bars("CpG cytosines", data),
            ],
            tip: (i) =>
              "Depth  " +
              count(keys[i]) +
              "×\nAt depth  " +
              count(hist[keys[i]] || 0) +
              "\n≥" +
              count(keys[i]) +
              "×  " +
              count(covered[i]) +
              " / " +
              count(denominator) +
              "\nReference covered  " +
              percent(covered[i], denominator, 4),
          }),
        },
      ];
    });
  tabs(byId("depth-tabs"), "View", ["Depth", "Cumulative"], draw);
  if (range.tail) el(byId("depth-tabs"), "p", "note", range.tail);
  draw(0);
}
function mbiasPlot(mapping, execution) {
  const box = byId("mbias");
  el(
    box,
    "p",
    "note",
    "Methylation by position in the read, with the number of calls at each position below.",
  );
  const controls = div(box, "controls");
  const show = workspace(box, "m-bias", true, "mbias");
  let end = 0,
    context = 0,
    full = 0;
  const draw = () => {
    const profile = end ? execution.mbias.far_end : execution.mbias.pre_exclusion;
    const settings = execution.methylation_settings;
    const mask = end ? settings?.end_excluded_bases_3p : settings?.end_excluded_bases;
    const length = maximum(Object.keys(profile).map(Number));
    const panels = (mapping.single_end ? ["r1"] : ["r1", "r2"]).map((mate, j) => ({
      title: mate.toUpperCase(),
      caption: [
        "M-bias · " +
          mate.toUpperCase() +
          " · " +
          ["CpG", "CHG", "CHH"][context] +
          " · " +
          (end ? "Actual 3′" : "5′"),
      ],
      ignore: mask?.[j] || 0,
      rows: Array.from({ length }, (_, i) => {
        const c = profile[i + 1]?.[mate][context];
        if (!c) return { n: 0, total: 0 };
        const n = c.c2t_m + c.g2a_m;
        return { n, total: n + c.c2t_u + c.g2a_u };
      }),
    }));
    show(() =>
      profiles(
        panels,
        end ? "Distance from actual 3′ end (bp)" : "Position from 5′ end (bp)",
        "Methylation",
        ["CpG", "CHG", "CHH"][context] + " calls",
        true,
        full,
      ),
    );
  };
  tabs(
    controls,
    "Read end",
    ["5′", "3′"],
    (i) => {
      end = i;
      draw();
    },
    0,
    true,
  );
  tabs(
    controls,
    "Context",
    ["CpG", "CHG", "CHH"],
    (i) => {
      context = i;
      draw();
    },
    0,
    true,
  );
  tabs(
    controls,
    "Scale",
    ["Auto", "0–100%"],
    (i) => {
      full = i;
      draw();
    },
    0,
    true,
  );
  draw();
}
function renderAssay(mapping, execution) {
  if (execution.methylation_details) coveragePlot(execution.methylation_details);
  if (execution.methylation_details?.non_conversion)
    retentionPlot(execution.methylation_details.non_conversion);
  if (execution.mbias) mbiasPlot(mapping, execution);
}

function retentionOption(histogram, rate, log = true, rateLabel) {
  const total = sum(histogram);
  const y = axis("Molecules", undefined, true);
  if (log) {
    const exponent = Math.max(1, Math.ceil(Math.log10(maximum(histogram) || 1)));
    const ticks = Array.from({ length: exponent + 1 }, (_, i) => 10 ** i);
    // ECharts otherwise starts log bars at 1, hiding all singleton bins.
    Object.assign(y, { type: "log", logBase: 10, min: 0.5, startValue: 0.5, max: 10 ** exponent });
    y.axisLabel.customValues = y.splitLine.customValues = ticks;
  }
  // Empty bins stay on the baseline so axis hover can still find their raw counts.
  const series = bars(
    "Molecules",
    histogram.map((n, i) => [5 * i + 2.5, n || y.min]),
  );
  series.markLine = marker(50, "50%");
  if (rate) {
    const cutoff = ratio(rate.numerator, rate.denominator);
    const formatted = rateLabel ?? cutoff + "%";
    series.markArea = {
      silent: true,
      itemStyle: { color: color("exclude") },
      data: [[{ xAxis: cutoff }, { xAxis: 100 }]],
    };
    if (formatted !== "50%") {
      const { label, lineStyle } = marker(cutoff, formatted, true);
      // Allow for a 240 px inner plot at print width and the marker padding.
      const px = 240 / 100;
      const gap = Math.abs(cutoff - 50) * px;
      const width = textWidth(formatted);
      const fixed = series.markLine.label;
      const placeLeft = (target) => Object.assign(target, { align: "right", padding: [0, 6, 0, 0] });
      if (cutoff < 50) {
        if (gap < width + 14) {
          if (cutoff * px >= width + 8) placeLeft(label);
          else fixed.padding = [0, 0, 0, 6 + width + 14 - gap];
        }
      } else {
        const left = (100 - cutoff) * px < width + 12;
        if (left) placeLeft(label);
        if (gap < textWidth("50%") + 14 + (left ? width : 0)) placeLeft(fixed);
      }
      series.markLine.data.push({ xAxis: cutoff, label, lineStyle });
    }
  }
  const option = plot({
    x: "Retention",
    formatX: (v) => v + "%",
    max: 100,
    zoom: false,
    y,
    series: [series],
    tip: (i) =>
      "Retention  " +
      5 * i +
      "% to " +
      (i === 19 ? "100%" : "<" + 5 * (i + 1) + "%") +
      "\nMolecules  " +
      count(histogram[i]) +
      "\nShare  " +
      (histogram[i] ? percent(histogram[i], total, 4) : "0%"),
  });
  option.xAxis.interval = 20;
  return option;
}

function retentionPlot(qc) {
  const box = byId("retention");
  const filter = qc.applied_filter;
  const show = workspace(box, "non-cpg-retention", false);
  const note = el(box, "p", "note");
  const labels = ["CH", "CpY"];
  let i = filter?.context === "cpy" ? 1 : 0;
  let log = true;
  const draw = () =>
    show(() => {
      const context = labels[i].toLowerCase();
      const { retention_histogram: hist, insufficient_callable_sites: low } =
        qc.pre_filter[context];
      const rate = filter?.context === context ? filter.min_rate : null;
      const total = sum(hist);
      note.textContent =
        count(total) + " molecules with ≥5 callable sites · " + count(low) + " with <5";
      if (!total) return [];
      return [
        {
          caption: [
            "Non-CpG retention per molecule · " +
              labels[i] +
              " · ≥5 callable sites · " +
              (log ? "Log" : "Linear"),
          ],
          option: retentionOption(hist, rate, log, box.dataset.rate),
        },
      ];
    });
  const controls = byId("retention-tabs");
  tabs(
    controls,
    "Context",
    labels,
    (index) => {
      i = index;
      draw();
    },
    i,
    true,
  );
  tabs(
    controls,
    "Scale",
    ["Log", "Linear"],
    (index) => {
      log = index === 0;
      draw();
    },
    0,
    true,
  );
  draw();
}
