// A run of biased cycles at either end can dominate even the 95th percentile.
// Use the median absolute deviation of retained, visible cycles in both panels.
function profileScale(values, peak) {
  if (!values.length) return 100;
  const median = (v) => v.sort((a, b) => a - b)[Math.floor(v.length / 2)];
  const center = median(values);
  const mad = median(values.map((v) => Math.abs(v - center)));
  // Allow a broad shoulder without letting a biased end set the scale.
  const shoulder = values[Math.floor(values.length * 0.9)] * 1.25;
  const cap = Math.max(center * 2, center + 6 * mad, Math.min(center * 3, shoulder));
  const target = peak > cap * 1.5 && cap > 0 ? cap : peak;
  if (!target) return 1;
  return Math.min(100, 5 * niceStep((target * 1.05) / 5));
}
// Each mate has a rate plot and a separate strip for its denominator.
// For comparisons the strip follows A. Hover reports counts for both placements.
function profiles(panels, x, y, denominator, methylation, full = false) {
  const groups = panels.map((p) => (p.other ? [p.rows, p.other] : [p.rows]));
  if (!groups.flat().some((rows) => rows.some((r) => r.total))) return [];
  const strip = denominator + (groups.some((g) => g.length > 1) ? " · A" : "");
  const length = maximum(groups.flat().map((rows) => rows.length));
  const cycles = Array.from({ length }, (_, i) => i + 1);
  const data = groups.map((group) =>
    group.map((rows) =>
      cycles.map((n, i) => [n, rows[i] ? ratio(rows[i].n, rows[i].total) : null]),
    ),
  );
  // Reserve both full-range support and fractional percentage ticks across every zoom.
  const depthMax = maximum(panels.map((p) => maximum(p.rows.map((r) => r.total))));
  const left = gridLeft(["100%", "0.0001%", count(niceStep(Math.max(1, depthMax), true))]);
  function scales(first, last, panel) {
    const start = Math.max(0, Math.ceil(first) - 1),
      stop = Math.floor(last);
    const retained = [],
      peaks = [];
    let depth = 0;
    data.forEach((group, j) => {
      let peak = 0;
      group.forEach((series, k) => {
        for (const [n, v] of series.slice(start, stop)) {
          if (v === null) continue;
          peak = Math.max(peak, v);
          if (!k) depth = Math.max(depth, panels[j].rows[n - 1].total);
          if (n > (panels[j].ignore || 0)) retained.push(v);
        }
      });
      peaks.push(peak);
    });
    const top = full ? 100 : profileScale(retained, maximum(peaks));
    const max = niceStep(Math.max(1, depth), true);
    return {
      axes: [
        { ...percentAxis(top), gridIndex: 0 },
        {
          ...axis(strip, max, true),
          gridIndex: 1,
          interval: max,
          splitLine: { show: false },
          nameGap: 8,
          nameTextStyle: { ...text("ink-secondary"), align: "left" },
        },
      ],
      note: peaks[panel] > top ? "Peak " + peaks[panel].toFixed(2) + "%" : "",
    };
  }
  return panels.map(({ title, rows, ignore, caption, names }, j) => {
    if (!groups[j].some((g) => g.some((r) => r.total))) title += " · No observations";
    const series = data[j].map((values, k) =>
      line(names?.[k] ?? y, values, k ? "rust" : "blue", k ? 1.5 : 2),
    );
    if (ignore) {
      const edge = Math.min(length, ignore) + 0.5;
      series[0].markArea = {
        silent: true,
        itemStyle: { color: color("exclude") },
        data: [[{ xAxis: 0.5 }, { xAxis: edge }]],
      };
      series[0].markLine = marker(edge, count(ignore) + " bp ignored", true);
    }
    const scale = (first, last) => scales(first, last, j);
    const option = plot({
      min: 0.5,
      max: length + 0.5,
      x,
      y: scale(0.5, length + 0.5).axes,
      left,
      legend: series.length > 1,
      series,
      tip: (i) =>
        "Position  " +
        (i + 1) +
        " bp\n" +
        groups[j]
          .map((group, k) => {
            const { n, total } = group[i] ?? { n: 0, total: 0 };
            return (
              (names ? names[k] + " · " : "") +
              y +
              "  " +
              percent(n, total) +
              "\n" +
              (methylation
                ? "M  " + count(n) + "    U  " + count(total - n) + "    Total  " + count(total)
                : "Events  " + count(n) + "    " + denominator + "  " + count(total))
            );
          })
          .join("\n"),
    });
    const grid = { left, right: 8, outerBoundsMode: "none" };
    option.grid = [
      { ...grid, top: series.length > 1 ? 34 : 24, bottom: 128 },
      { ...grid, bottom: 46, height: 44 },
    ];
    option.xAxis = [
      {
        ...option.xAxis,
        gridIndex: 0,
        name: "",
        axisLabel: { show: false },
        axisTick: { show: false },
      },
      { ...option.xAxis, gridIndex: 1 },
    ];
    option.axisPointer = { link: [{ xAxisIndex: "all" }] };
    Object.assign(option.dataZoom[0], { xAxisIndex: [0, 1], minValueSpan: Math.min(9, length) });
    series.push({
      ...line(
        strip,
        cycles.map((n, i) => [n, rows[i]?.total ?? 0]),
        "support-line",
        1,
      ),
      xAxisIndex: 1,
      yAxisIndex: 1,
      step: "middle",
      areaStyle: { color: color("support"), opacity: 1 },
    });
    return { title, caption, scale, option };
  });
}
