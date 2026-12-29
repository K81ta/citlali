// Each workspace keeps its chart instances across tab changes and resizes.
const repaints = [];
const resize = new ResizeObserver((entries) => {
  for (const { target } of entries) if (target.clientWidth) target.chart?.resize();
});
const compact = new Intl.NumberFormat("en-US", { notation: "compact", maximumFractionDigits: 2 });
const line = (name, data, tone = "blue") => ({
  name,
  data,
  type: "line",
  showSymbol: false,
  connectNulls: false,
  lineStyle: { width: 2.4 },
  color: color(tone),
  emphasis: { disabled: true },
});
const bars = (name, data, tone = "blue") => ({
  name,
  data,
  type: "bar",
  color: color(tone),
  barMaxWidth: 38,
  barCategoryGap: "10%",
});
function marker(axis, value, label) {
  return {
    silent: true,
    symbol: "none",
    lineStyle: { type: "dashed", color: color("slate"), width: 1 },
    label: {
      show: !!label,
      position: "insideEndTop",
      formatter: label,
      color: color("muted"),
      fontSize: 11,
    },
    data: [{ [axis + "Axis"]: value }],
  };
}
// Keep the last tick on a grid line even when the ceiling is a percentage.
function niceStep(value) {
  const unit = 10 ** Math.floor(Math.log10(value || 1));
  const tick = [1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10].find((n) => n * unit >= value);
  return Number((tick * unit).toPrecision(5));
}
function axis(name, max, integer = false) {
  return {
    name,
    nameTextStyle: { align: "left" },
    type: "value",
    min: 0,
    max,
    interval: max ? max / (max === 100 ? 4 : 5) : undefined,
    minInterval: integer ? 1 : undefined,
    splitNumber: 4,
    axisLabel: { color: color("muted"), formatter: (n) => compact.format(n), hideOverlap: true },
    splitLine: { lineStyle: { color: color("line") } },
  };
}
function plot({ x, y, labels, series, tip, right, legend = false, zoom = true, min = 0, max }) {
  const ink = color("muted");
  if (right) right.nameTextStyle = { align: "right" };
  return {
    grid: {
      top: legend ? 48 : 34,
      left: 12,
      right: 16,
      bottom: 38,
      outerBoundsMode: "same",
      outerBoundsContain: "axisLabel",
    },
    legend: {
      show: legend,
      top: 0,
      itemGap: 10,
      textStyle: { color: ink },
      itemWidth: 16,
      itemHeight: 8,
    },
    xAxis: {
      type: labels ? "category" : "value",
      data: labels,
      min: labels ? undefined : min,
      max,
      name: x,
      nameLocation: "middle",
      nameGap: 27,
      minInterval: 1,
      splitNumber: 6,
      axisLabel: {
        interval:
          labels?.length >= 30
            ? (i, v) => Number(v) % (labels.length > 110 ? 20 : 10) === 0 || i === 0
            : "auto",
        color: ink,
        hideOverlap: true,
        formatter: (n) => (labels || Number.isInteger(n) ? n : ""),
      },
      axisLine: { lineStyle: { color: color("line") } },
      splitLine: { show: false },
    },
    yAxis: right ? [y, right] : y,
    tooltip: {
      trigger: "axis",
      confine: true,
      renderMode: "richText",
      transitionDuration: 0,
      hideDelay: 0,
      backgroundColor: color("paper"),
      borderColor: color("line"),
      textStyle: { color: color("ink"), fontSize: 13, lineHeight: 21 },
      axisPointer: { type: "cross", snap: true, label: { show: false } },
      position: ([px, py], params, dom, rect, { viewSize: [w, h], contentSize: [tw, th] }) => [
        px + tw + 18 < w ? px + 18 : Math.max(0, px - tw - 18),
        Math.max(0, Math.min(h - th, py - th / 2)),
      ],
      formatter: (points) => (points?.[0] ? tip(points[0].dataIndex, points[0].axisValue) : ""),
    },
    dataZoom: zoom
      ? [
          {
            type: "inside",
            zoomOnMouseWheel: "ctrl",
            moveOnMouseWheel: false,
            xAxisIndex: 0,
            filterMode: "filter",
            minValueSpan: 1,
            throttle: 30,
          },
        ]
      : [],
    series,
  };
}
function workspace(box, name, zoom = true) {
  const tools = div(box.querySelector(".head"), "actions");
  const plots = div(box.querySelector("[data-plots]") || box, "plots grid");
  const items = [];
  const reset =
    zoom &&
    button(tools, "Reset", () =>
      items[0].chart.dispatchAction({ type: "dataZoom", start: 0, end: 100 }),
    );
  if (reset) reset.hidden = true;
  const menu = el(tools, "details", "export");
  el(menu, "summary", "", "Export ▾");
  const formats = div(menu, "formats");
  for (const type of ["svg", "png"])
    button(formats, type.toUpperCase(), () => {
      menu.open = false;
      saveCharts(items, name, type);
    });
  menu.addEventListener("keydown", (e) => {
    if (e.key === "Escape") menu.open = false;
  });
  document.addEventListener("click", (e) => {
    if (!menu.contains(e.target)) menu.open = false;
  });
  let domain, range;
  function sync(item) {
    const z = item.chart.getOption().dataZoom?.[0];
    if (!z) return;
    range = z.start > 0 || z.end < 100 ? { start: z.start, end: z.end } : null;
    reset.hidden = !range;
    if (item.scale) {
      const { axes, note } = item.scale(z.startValue, z.endValue);
      item.chart.setOption({ yAxis: axes });
      item.peak.textContent = note;
      item.caption = [...item.labels, ...(note ? [note] : [])];
    }
  }
  let build;
  const draw = () => {
    const specs = build();
    tools.hidden = !specs.length;
    while (items.length > specs.length) {
      const { panel, host, chart } = items.pop();
      resize.unobserve(host);
      chart.dispose();
      panel.remove();
    }
    plots.querySelector(".empty")?.remove();
    if (!specs.length) el(plots, "p", "empty", "No observations for this selection");
    while (items.length < specs.length) {
      const panel = div(plots);
      const title = el(panel, "h4");
      const peak = el(panel, "span", "peak");
      const host = div(panel, "plot");
      // The renderer cancels wheel events before checking the zoom modifier.
      // Leave the browser's default scrolling intact, including over SVG paths.
      if (zoom) {
        const pageScroll = (e) => {
          if (!e.ctrlKey) e.stopPropagation();
        };
        for (const type of ["wheel", "mousewheel"])
          host.addEventListener(type, pageScroll, { capture: true, passive: true });
      }
      const chart = echarts.init(host, null, { renderer: "svg" });
      host.chart = chart;
      resize.observe(host);
      const item = { panel, title, peak, host, chart };
      chart.on("datazoom", () => sync(item));
      items.push(item);
    }
    const x = specs[0]?.option.xAxis;
    const key = JSON.stringify([x?.name, x?.min, x?.max, x?.data]);
    if (domain !== key) range = null;
    domain = key;
    specs.forEach(({ title, option, caption, scale }, i) => {
      const item = items[i];
      item.labels = item.caption = caption ?? (title ? [title] : []);
      item.scale = scale;
      item.peak.textContent = "";
      if (range && option.dataZoom?.length) Object.assign(option.dataZoom[0], range);
      item.title.hidden = !title;
      item.title.textContent = title || "";
      item.chart.resize();
      item.chart.setOption(
        {
          animation: false,
          backgroundColor: color("paper"),
          aria: { enabled: true },
          textStyle: { fontFamily: "Arial, sans-serif", color: color("muted") },
          ...option,
        },
        { notMerge: true },
      );
      if (zoom) sync(item);
    });
    if (items.length > 1) {
      items.forEach((item) => (item.chart.group = name));
      echarts.connect(name);
    }
  };
  repaints.push(draw);
  return (factory) => {
    build = factory;
    draw();
  };
}

// Compose synchronized panels into one vector graphic. Rasterize that same view for PNG.
async function saveCharts(items, name, type) {
  const ns = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(ns, "svg");
  const background = document.createElementNS(ns, "rect");
  background.setAttribute("width", "100%");
  background.setAttribute("height", "100%");
  background.setAttribute("fill", color("paper"));
  svg.append(background);
  let width = 0,
    height = 0;
  for (const { chart, caption } of items) {
    const panel = new DOMParser().parseFromString(
      chart.renderToSVGString(),
      "image/svg+xml",
    ).documentElement;
    const dy = caption.length * 24;
    caption.forEach((text, i) => {
      const label = document.createElementNS(ns, "text");
      label.textContent = text;
      label.setAttribute("font-family", "Arial, sans-serif");
      label.setAttribute("font-size", "13");
      label.setAttribute("x", width + 10);
      label.setAttribute("y", i * 24 + 16);
      label.setAttribute("fill", color("ink"));
      svg.append(label);
    });
    panel.setAttribute("x", width);
    panel.setAttribute("y", dy);
    svg.append(panel);
    width += chart.getWidth();
    height = Math.max(height, chart.getHeight() + dy);
  }
  svg.setAttribute("width", width);
  svg.setAttribute("height", height);

  const url = URL.createObjectURL(
    new Blob([new XMLSerializer().serializeToString(svg)], { type: "image/svg+xml" }),
  );
  const a = document.createElement("a");
  a.download = name + "." + type;
  a.href = url;
  try {
    if (type === "png") {
      const img = new Image();
      img.src = url;
      await img.decode();
      const canvas = document.createElement("canvas");
      canvas.width = width * 2;
      canvas.height = height * 2;
      canvas.getContext("2d").drawImage(img, 0, 0, canvas.width, canvas.height);
      a.href = canvas.toDataURL();
    }
    a.click();
  } finally {
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
}
function rawCycles(rows, quality, x = "Cycle (bp)") {
  const labels = rows.map((_, i) => i + 1);
  const bases = ["A", "C", "G", "T", "N / other"];
  const series = quality
    ? [
        {
          ...line(
            "Mean Phred",
            rows.map((r) => (r.raw_bases ? r.phred_sum / r.raw_bases : null)),
          ),
          markLine: { ...marker("y", 20), data: [{ yAxis: 20 }, { yAxis: 30 }] },
        },
      ]
    : bases.map((base, j) =>
        line(
          base,
          rows.map((r) => ratio(r.bases[j], r.raw_bases)),
          colors[j],
        ),
      );
  const peak = maximum(series.map((s) => maximum(s.data)));
  const ceiling = quality
    ? Math.max(42, Math.ceil((peak + 1) / 5) * 5)
    : Math.min(100, Math.ceil((peak + 2) / 5) * 5);
  const y = axis(quality ? "Mean Phred" : "Bases (%)", ceiling);
  if (quality && ceiling === 42) y.interval = 7;
  return plot({
    labels,
    x,
    y,
    series,
    legend: !quality,
    tip: (i) => {
      const r = rows[i];
      return (
        x +
        "  " +
        labels[i] +
        "\nBases  " +
        count(r.raw_bases) +
        "\n" +
        (quality
          ? "Mean Phred  " + (r.raw_bases ? (r.phred_sum / r.raw_bases).toFixed(2) : "—")
          : bases
              .map(
                (base, j) =>
                  base + "  " + count(r.bases[j]) + "  ·  " + percent(r.bases[j], r.raw_bases),
              )
              .join("\n"))
      );
    },
  });
}
