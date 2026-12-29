function coveragePlot(details) {
  const hist = details.site_depth_histogram;
  const keys = bins(hist);
  const denominator = 2 * details.cpg_coverage.reference_cpgs;
  let running = 0;
  const covered = keys.map((_, i) => (running += hist[keys[keys.length - i - 1]] || 0)).reverse();
  let view = 0;
  const range = histogramWindow(byId("depth"), hist, "×", () => draw(view));
  const show = workspace(byId("depth"), "cpg-depth");
  const draw = (cumulative) =>
    show(() => {
      view = cumulative;
      if (!range.total) return [];
      const values = keys.map((k, i) =>
        cumulative ? ratio(covered[i], denominator) : hist[k] || 0,
      );
      const end = range.end();
      const data = keys.filter((k) => k <= end).map((k, i) => [k, values[i]]);
      return [
        {
          caption: [cumulative ? "Reference CpG cytosines covered at or above depth" : "CpG depth"],
          option: plot({
            min: 0.5,
            max: end + 0.5,
            x: "Depth (×)",
            y: cumulative
              ? percentAxis(Math.min(100, 5 * niceStep(maximum(values) / 5)))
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
  if (execution.mbias) mbiasPlot(mapping, execution);
}
