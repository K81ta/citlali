function strandBalance(parent, name = "Share of classified fragments") {
  const box = card(parent, name, "strands");
  const summary = el(box, "p");
  const show = workspace(box, "bisulfite-strands", false);
  return (s, label = "") => {
    box.hidden = !s;
    if (!s) {
      show(() => []);
      return;
    }
    const names = ["OT", "CTOT", "CTOB", "OB"];
    const values = names.map((key) => s[key.toLowerCase()]);
    const total = sum(values);
    const share = (n) => (total ? percent(n, total, 1) : "0.0%");
    summary.textContent =
      label + count(total) + " classified  ·  " + count(s.unclassified) + " unclassified";
    show(() =>
      !total && !s.unclassified
        ? []
        : [
            {
              caption: [name, summary.textContent],
              option: {
                grid: {
                  left: 53,
                  right: Math.max(103, (count(maximum(values)).length + 11) * 7.6),
                  top: 2,
                  bottom: 4,
                },
                xAxis: { type: "value", min: 0, max: 100, show: false },
                yAxis: {
                  type: "category",
                  inverse: true,
                  data: names,
                  axisTick: { show: false },
                  axisLine: { show: false },
                  axisLabel: { color: color("ink"), fontWeight: 600 },
                },
                tooltip: {
                  trigger: "axis",
                  renderMode: "richText",
                  confine: true,
                  formatter: (p) => {
                    if (!p?.[0]) return "";
                    const i = p[0].dataIndex;
                    return (
                      names[i] +
                      "  " +
                      count(values[i]) +
                      " / " +
                      count(total) +
                      "  ·  " +
                      share(values[i])
                    );
                  },
                },
                series: [
                  {
                    ...bars(
                      "Classified (%)",
                      values.map((v, i) => ({
                        value: ratio(v, total) ?? 0,
                        itemStyle: { color: color(colors[i]), borderRadius: 4 },
                      })),
                    ),
                    barWidth: 20,
                    showBackground: true,
                    backgroundStyle: { color: color("bg"), borderRadius: 4 },
                    label: {
                      show: true,
                      position: "right",
                      fontFamily: "monospace",
                      color: color("ink"),
                      formatter: (p) =>
                        count(values[p.dataIndex]) + " (" + share(values[p.dataIndex]) + ")",
                    },
                  },
                ],
              },
            },
          ],
    );
  };
}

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
function profiles(panels, x, y, denominator, methylation, full = false) {
  const length = maximum(panels.map((p) => p.rows.length));
  if (!panels.some((p) => p.rows.some((r) => r.total))) return [];
  const cycles = Array.from({ length }, (_, i) => i + 1);
  const data = panels.map(({ rows }) =>
    cycles.map((n, i) => [n, rows[i] ? ratio(rows[i].n, rows[i].total) : null]),
  );
  function scales(first, last, panel) {
    const start = Math.max(0, Math.ceil(first) - 1);
    const stop = Math.floor(last);
    const retained = [],
      peaks = [];
    let depth = 0;
    data.forEach((series, j) => {
      let peak = 0;
      for (const [n, v] of series.slice(start, stop)) {
        if (v === null) continue;
        peak = Math.max(peak, v);
        depth = Math.max(depth, panels[j].rows[n - 1].total);
        if (n > (panels[j].ignore || 0)) retained.push(v);
      }
      peaks.push(peak);
    });
    const top = full ? 100 : profileScale(retained, maximum(peaks));
    const right = axis(denominator, 5 * Math.max(1, niceStep(depth / 5)), true);
    right.splitLine = { show: false };
    const left = axis(y, top);
    right.nameTextStyle = { align: "right" };
    return {
      axes: [left, right],
      note: peaks[panel] > top ? "Above scale · peak " + peaks[panel].toFixed(2) + "%" : "",
    };
  }
  return panels.map(({ title, rows, ignore, caption }, j) => {
    if (!rows.some((r) => r.total)) title += " · No observations";
    const pct = {
      ...line(y, data[j]),
      showSymbol: true,
      symbolSize: 4,
      symbol: "circle",
      showAllSymbol: true,
    };
    if (ignore)
      pct.markArea = {
        silent: true,
        itemStyle: { color: color("amber"), opacity: 0.22 },
        data: [[{ xAxis: 0.5 }, { xAxis: Math.min(length, ignore) + 0.5 }]],
      };
    const background = bars(
      denominator,
      cycles.map((n, i) => [n, rows[i]?.total ?? 0]),
      "bars",
    );
    background.yAxisIndex = 1;
    const scale = (first, last) => scales(first, last, j);
    const [left, right] = scale(0.5, length + 0.5).axes;
    return {
      title,
      caption,
      scale,
      option: plot({
        min: 0.5,
        max: length + 0.5,
        x,
        y: left,
        right,
        series: [background, pct],
        tip: (i) => {
          const { n, total } = rows[i] ?? { n: 0, total: 0 };
          return (
            "Position  " +
            (i + 1) +
            " bp\n" +
            y +
            "  " +
            percent(n, total) +
            "\n" +
            (methylation
              ? "M  " + count(n) + "    U  " + count(total - n) + "\nTotal  " + count(total)
              : "Events  " + count(n) + "\n" + denominator + "  " + count(total))
          );
        },
      }),
    };
  });
}
