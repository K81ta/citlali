// Each figure keeps its chart instances across tab changes and resizes.
const repaints = [];
const resize = new ResizeObserver((entries) => {
  for (const { target } of entries) if (target.clientWidth) target.chart?.resize();
});
const text = (tone = "ink-muted") => ({
  color: color(tone),
  fontFamily: color("sans"),
  fontSize: 12,
});
const labelsFor = (formatter) => ({ ...text(), formatter, margin: 8, hideOverlap: true });
function line(name, data, tone = "blue", width = 2) {
  // A line cannot show a single observation between gaps. Mark only those points.
  const present = (i) => data[i]?.[1] != null;
  const isolated = (_, i) => present(i) && !present(i - 1) && !present(i + 1);
  return {
    name,
    data,
    type: "line",
    color: color(tone),
    showSymbol: data.some(isolated),
    symbol: "circle",
    symbolSize: (v, p) => (isolated(v, p.dataIndex) ? 4 : 0),
    lineStyle: { width, cap: "round", join: "round", type: tone === "gray" ? [3, 3] : "solid" },
    emphasis: { disabled: true },
  };
}
const bars = (name, data, tone = "blue") => ({
  name,
  data,
  type: "bar",
  color: color(tone),
  barMaxWidth: 24,
  barCategoryGap: 0,
  emphasis: { disabled: true },
});
function marker(value, label, boundary = false) {
  return {
    silent: true,
    symbol: "none",
    lineStyle: {
      type: boundary ? "solid" : [6, 4],
      color: color(boundary ? "rust" : "ink-secondary"),
      width: 1,
    },
    label: {
      ...text("ink-secondary"),
      position: "insideEndTop",
      rotate: 0,
      align: "left",
      padding: [0, 0, 0, 6],
      formatter: label,
    },
    data: [{ xAxis: value }],
  };
}
function niceStep(value, support = false) {
  const unit = 10 ** Math.floor(Math.log10(value || 1));
  const step = [1, support ? 1.2 : 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10].find(
    (n) => n * unit >= value * (1 - 1e-9),
  );
  return Number((step * unit).toPrecision(5));
}
function axis(name, max, integer = false) {
  return {
    name,
    nameLocation: "end",
    nameGap: 10,
    nameTextStyle: { ...text("ink-secondary"), align: "left" },
    type: "value",
    min: 0,
    max,
    interval: max && (!integer || Number.isInteger(max / 5)) ? max / 5 : undefined,
    minInterval: integer ? 1 : undefined,
    splitNumber: 4,
    axisLine: { show: false },
    axisTick: { show: false },
    axisLabel: labelsFor(count),
    splitLine: { lineStyle: { color: color("grid"), width: 1 } },
  };
}
function percentAxis(top) {
  return { ...axis("", top), axisLabel: labelsFor((v) => +v.toFixed(4) + "%") };
}
// Keep the plot rectangle independent of ECharts' automatic label layout.
let tickContext;
function textWidth(label) {
  tickContext ??= document.createElement?.("canvas").getContext("2d");
  if (tickContext) tickContext.font = "12px " + color("sans");
  return tickContext ? tickContext.measureText(label).width : label.length * 8;
}
function gridLeft(labels, small = false) {
  return Math.max(small ? 34 : 44, Math.ceil(maximum(labels.map(textWidth))) + 14);
}
function paddedAxis(y, left) {
  return { ...y, nameTextStyle: { ...y.nameTextStyle, padding: [0, 0, 0, -left] } };
}
function tickLabels(y, series) {
  const format = y.axisLabel.formatter;
  if (y.axisLabel.customValues) return y.axisLabel.customValues.map(format);
  let top = y.max;
  if (top === undefined) {
    let peak = 1;
    for (const { data } of series) {
      for (const point of data) {
        const value = Array.isArray(point) ? point[1] : (point?.value ?? point);
        if (typeof value === "number") peak = Math.max(peak, value);
      }
    }
    top = y.type === "log" ? 10 ** Math.ceil(Math.log10(peak)) : niceStep(peak * 1.1);
  }
  const labels = [format(y.min), format(top)];
  // Decimal positions between the bounds can have more digits than either end.
  if (y.interval) {
    for (let i = 1; y.min + i * y.interval < top; i++) labels.push(format(y.min + i * y.interval));
  }
  return labels;
}
function plot({
  x,
  y,
  labels,
  formatX = count,
  series,
  tip,
  legend = false,
  zoom = true,
  min = 0,
  max,
  small = false,
  left = gridLeft(tickLabels(y, series), small),
}) {
  let right = small ? 4 : 12;
  if (!labels && max !== undefined) {
    // Histograms end half a bin beyond the last integer tick.
    right = Math.max(right, Math.ceil(textWidth(formatX(Math.floor(max))) / 2) + 6);
  }
  const baseline = { color: color("rule-strong"), width: 1 };
  return {
    grid: {
      top: small ? 14 : legend ? 34 : 30,
      left,
      right,
      bottom: 44,
      outerBoundsMode: "none",
    },
    legend: {
      show: legend,
      selectedMode: false,
      top: 2,
      left: 0,
      padding: 0,
      itemGap: 18,
      icon: "rect",
      textStyle: text("ink-secondary"),
      itemWidth: 16,
      itemHeight: 2,
      data: series.map((s) => s.name),
    },
    xAxis: {
      type: labels ? "category" : "value",
      data: labels,
      min: labels ? undefined : min,
      max,
      name: x,
      nameLocation: "middle",
      nameGap: 26,
      nameTextStyle: text("ink-secondary"),
      minInterval: 1,
      splitNumber: 6,
      axisLabel: labelsFor((v) => (labels ? v : Number.isInteger(v) ? formatX(v) : "")),
      axisLine: { show: true, onZero: false, lineStyle: baseline },
      axisTick: { show: !labels, length: 4, lineStyle: baseline },
      splitLine: { show: false },
    },
    yAxis: Array.isArray(y) ? y : paddedAxis(y, left),
    tooltip: {
      trigger: "axis",
      confine: true,
      renderMode: "richText",
      transitionDuration: 0,
      hideDelay: 0,
      borderRadius: 0,
      shadowBlur: 0,
      shadowColor: "transparent",
      shadowOffsetX: 0,
      shadowOffsetY: 0,
      backgroundColor: color("bg"),
      borderColor: color("rule-strong"),
      borderWidth: 1,
      padding: [8, 10],
      textStyle: { ...text("ink"), lineHeight: 18 },
      axisPointer: {
        type: "line",
        snap: true,
        lineStyle: { color: color("ink-muted"), width: 1, type: "solid" },
      },
      position: ([px, py], params, dom, rect, { viewSize: [w, h], contentSize: [tw, th] }) => [
        px + tw + 16 < w ? px + 16 : Math.max(0, px - tw - 16),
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
function workspace(box, name, zoom = true, size = "", layout = "pair") {
  const tools = box.querySelector(".actions") || div(box.querySelector(".head"), "actions");
  const plots = div(box, "plots " + layout);
  const items = [];
  const reset =
    zoom &&
    button(tools, "Reset", () =>
      items[0].chart.dispatchAction({ type: "dataZoom", start: 0, end: 100 }),
    );
  if (reset) {
    reset.hidden = true;
    tools.prepend(reset);
  }
  const menu = el(tools, "details", "export");
  el(menu, "summary", "", "Export");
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
      const panel = el(plots, "div");
      const title = el(panel, "h4");
      const peak = el(panel, "span", "peak");
      const host = div(panel, "plot " + size);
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
    const axes = specs[0]?.option.xAxis;
    const x = Array.isArray(axes) ? axes.at(-1) : axes;
    const key = JSON.stringify([x?.name, x?.min, x?.max, x?.data]);
    if (domain !== key) range = null;
    domain = key;
    specs.forEach(({ title, option, caption, scale }, i) => {
      const item = items[i];
      item.labels = item.caption = caption ?? [
        box.querySelector(".head").firstElementChild.textContent,
        ...(title ? [title] : []),
      ];
      item.scale = scale;
      item.peak.textContent = "";
      if (range && option.dataZoom?.length) Object.assign(option.dataZoom[0], range);
      item.title.hidden = !title;
      item.title.textContent = title || "";
      item.chart.resize();
      item.chart.setOption(
        {
          animation: false,
          backgroundColor: color("bg"),
          aria: { enabled: true },
          textStyle: { ...text() },
          ...option,
        },
        { notMerge: true },
      );
      if (zoom) sync(item);
    });
    if (zoom && items.length > 1) {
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
  background.setAttribute("fill", color("bg"));
  svg.append(background);
  let width = 0,
    height = 0;
  // Wrap captions at the actual panel width. Keep all panel baselines aligned.
  const context = document.createElement("canvas").getContext("2d");
  context.font = "13px " + color("sans");
  const captions = items.map(({ chart, caption }) =>
    caption.flatMap((label) => {
      const lines = [""];
      for (const word of label.split(" ")) {
        const next = (lines.at(-1) + " " + word).trim();
        if (context.measureText(next).width > chart.getWidth() - 20) lines.push(word);
        else lines[lines.length - 1] = next;
      }
      return lines;
    }),
  );
  const key = items[0].panel.closest("section").querySelector(".key:not([hidden])");
  const dy = maximum(captions.map((lines) => lines.length)) * 24 + (key ? 24 : 0);
  if (key) {
    let x = 10;
    for (const entry of key.children) {
      const swatch = document.createElementNS(ns, "rect");
      swatch.setAttribute("x", x);
      swatch.setAttribute("y", 6);
      swatch.setAttribute("width", 10);
      swatch.setAttribute("height", 10);
      swatch.setAttribute("fill", getComputedStyle(entry.firstElementChild).backgroundColor);
      const label = document.createElementNS(ns, "text");
      label.setAttribute("x", x + 16);
      label.setAttribute("y", 16);
      label.setAttribute("font-family", color("sans"));
      label.setAttribute("font-size", 13);
      label.setAttribute("fill", color("ink"));
      label.textContent = entry.textContent;
      svg.append(swatch, label);
      x += context.measureText(entry.textContent).width + 36;
    }
  }
  for (const [index, { host, chart }] of items.entries()) {
    chart.dispatchAction({ type: "hideTip" });
    chart.dispatchAction({ type: "updateAxisPointer", currTrigger: "leave" });
    chart.getZr().flush();
    // Serialize the live SVG once. Re-parsing ECharts markup loses quoted font names.
    const panel = host.querySelector("svg").cloneNode(true);
    panel.removeAttribute("style");
    captions[index].forEach((text, i) => {
      const label = document.createElementNS(ns, "text");
      label.textContent = text;
      label.setAttribute("font-family", color("sans"));
      label.setAttribute("font-size", "13");
      label.setAttribute("x", width + 10);
      label.setAttribute("y", i * 24 + (key ? 40 : 16));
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
const bases = ["A", "C", "G", "T", "Other"];
const baseTones = ["green", "blue", "plum", "rust", "gray"];
function phredAxis(peak) {
  const y = axis("", Math.max(42, Math.ceil((peak + 1) / 5) * 5));
  if (y.max === 42) y.interval = 7;
  return y;
}
function rawCycles(rows, quality, x = "Cycle") {
  const series = quality
    ? [
        line(
          "Mean Phred",
          rows.map((r, i) => [i + 1, r.raw_bases ? r.phred_sum / r.raw_bases : null]),
        ),
      ]
    : bases.map((base, j) =>
        line(
          base,
          rows.map((r, i) => [i + 1, ratio(r.bases[j], r.raw_bases)]),
          baseTones[j],
          1.5,
        ),
      );
  const peak = maximum(series.map((s) => maximum(s.data.map((d) => d[1]))));
  const top = Math.min(100, Math.max(20, Math.ceil(peak / 20) * 20));
  const y = quality ? phredAxis(peak) : percentAxis(top);
  if (!quality) y.interval = top >= 60 ? 20 : 10;
  return plot({
    min: 0.5,
    max: rows.length + 0.5,
    x,
    y,
    series,
    legend: !quality,
    tip: (i) => {
      const r = rows[i];
      return (
        x +
        "  " +
        (i + 1) +
        "\nBases  " +
        count(r.raw_bases) +
        "\n" +
        (quality
          ? "Mean Phred  " + (r.raw_bases ? (r.phred_sum / r.raw_bases).toFixed(2) : "–")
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
function rawPanels(mates, quality, x, label) {
  if (!mates.some((rows) => rows.some((r) => r.raw_bases))) return [];
  const options = mates.map((rows) => rawCycles(rows, quality, x));
  const y = options.reduce((a, b) => (a.yAxis.max >= b.yAxis.max ? a : b)).yAxis;
  const max = maximum(options.map((o) => o.xAxis.max));
  const left = maximum(options.map((o) => o.grid.left));
  const right = maximum(options.map((o) => o.grid.right));
  return options.map((option, i) => {
    option.grid.left = left;
    option.grid.right = right;
    option.yAxis = paddedAxis(y, left);
    option.xAxis.max = max;
    const title = "R" + (i + 1);
    return { title, caption: [label + " · " + title], option };
  });
}
