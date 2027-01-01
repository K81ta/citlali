const { placements, conditions, comparisons, paired, sweep } = report;
const axes = ["R1 5′", "R2 5′", "R1 3′", "R2 3′"];
const mates = paired ? ["R1", "R2"] : ["R1"];
const lengths = (v) =>
  paired ? v[0] + "," + v[1] + " / " + v[2] + "," + v[3] : v[0] + " / " + v[2];
const placementLabel = (p, i) => "P" + i + ", trim " + lengths(p.trim);
const diagnostics = (i) => placements[i].diagnostics;
const calls = (c) => c.methylated + c.unmethylated;
const rate = (c) => ratio(c.methylated, calls(c));
const delta = (a, b) => (a === null || b === null ? null : b - a);
const signed = (n, places = 0) =>
  n === null
    ? "–"
    : !Number(n.toFixed(places))
      ? "0"
      : (n > 0 ? "+" : "−") + (places ? Math.abs(n).toFixed(places) : count(Math.abs(n)));

function selector(parent, label, choices, initial, change) {
  const select = el(el(parent, "label", "", label), "select");
  choices.forEach(([value, name]) => (el(select, "option", "", name).value = value));
  select.value = initial;
  select.onchange = () => change(Number(select.value));
  return select;
}
function endDiagnostics() {
  const box = byId("diagnostics");
  const metrics = ["M-bias", "Mismatches", "Clipping", "Base quality", "Base composition"];
  const ends = ["5p", "ordinary-3p", "read-through-3p"];
  const endNames = ["5′", "Ordinary 3′", "Read-through 3′"];
  const contexts = ["CpG", "CHG", "CHH"];
  const choices = placements.map((p, i) => [i, placementLabel(p, i)]);
  let a = Math.max(
      0,
      placements.findIndex((p) => p.trim.every((n) => n === 0)),
    ),
    b = -1;
  let metric = 0,
    end = 0,
    rawEnd = 0,
    context = 0,
    full = 0;
  tabs(div(box, "controls"), "Metric", metrics, (i) => {
    metric = i;
    draw();
  });
  const controls = div(box, "controls");
  const placement = selector(controls, "Placement A", choices, a, (i) => {
    a = i;
    draw();
  });
  const compare =
    choices.length > 1
      ? selector(controls, "Compare B", [[-1, "Off"], ...choices], b, (i) => {
          b = i;
          draw();
        })
      : null;
  const aligned = tabs(
    controls,
    "End",
    endNames,
    (i) => {
      end = i;
      draw();
    },
    0,
    true,
  );
  const contextTabs = tabs(
    controls,
    "Context",
    contexts,
    (i) => {
      context = i;
      draw();
    },
    0,
    true,
  );
  const scale = tabs(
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
  const raw = tabs(controls, "Raw end", ["Raw 5′", "Raw 3′"], (i) => {
    rawEnd = i;
    draw();
  });
  const show = workspace(box, "end-diagnostics", true, "mbias");
  function draw() {
    const input = metric >= 3;
    placement.parentElement.hidden = input;
    if (compare) compare.parentElement.hidden = input;
    aligned.hidden = scale.hidden = input;
    contextTabs.hidden = metric !== 0;
    raw.hidden = !input;
    const key = input ? (rawEnd ? "raw-3p" : "5p") : ends[end];
    const x = key === "5p" ? "Position from 5′ end (bp)" : "Distance from 3′ end (bp)";
    const cycles = (id, mate) =>
      diagnostics(id).cycles.filter((c) => c.mate === mate && c.end === key);
    if (input) {
      show(() =>
        rawPanels(
          mates.map((_, i) => report.input_cycles[i][rawEnd]),
          metric === 3,
          x,
          metrics[metric] + " · Raw " + (rawEnd ? "3′" : "5′"),
        ),
      );
      return;
    }
    const unit = [contexts[context] + " calls", "Compared bases", "Eligible bases"][metric];
    const y = ["Methylation", "Mismatches", "Clipped"][metric];
    const rows = (id, mate) =>
      !diagnostics(id).mapped
        ? []
        : cycles(id, mate).map((c) => {
            if (metric === 1) return { n: c.mismatches, total: c.compared };
            if (metric === 2) return { n: c.clipped, total: c.clip_eligible };
            const [m, u] = c.methylation[context];
            return { n: m, total: m + u };
          });
    const ids = b < 0 ? [a] : [a, b];
    const panels = mates.map((title) => ({
      title,
      rows: rows(a, title),
      other: b < 0 ? null : rows(b, title),
      names: ids.map((id, i) => (i ? "B" : "A") + " · P" + id),
      caption: [
        [title, metrics[metric], endNames[end], ...(metric === 0 ? [contexts[context]] : [])].join(
          " · ",
        ),
        ...ids.map((id, i) => (i ? "B" : "A") + " · " + placementLabel(placements[id], id)),
      ],
    }));
    show(() => profiles(panels, x, y, unit, metric === 0, full));
  }
  draw();
}
function lengthSummary(id) {
  const { known } = diagnostics(id).lengths;
  const total = sum(Object.values(known));
  let seen = 0;
  const median = Object.keys(known)
    .map(Number)
    .sort((a, b) => a - b)
    .find((k) => (seen += known[k]) * 2 >= total);
  return { total, median: median ?? null };
}
function trimAxis(values, metric) {
  const peak = niceStep(maximum(values.map(Math.abs)) || 1);
  const bound = metric === 2 ? peak : Math.ceil(peak);
  const y = axis("", bound, metric !== 2);
  if (values.some((v) => v < 0)) {
    y.min = -bound;
    if (!values.some((v) => v > 0)) y.max = 0;
    else if (metric === 2 || Number.isInteger(bound / 2)) y.interval = bound / 2;
  }
  return y;
}
function trimming() {
  const box = byId("effect");
  const controls = div(box, "controls");
  const available = axes
    .map((_, axis) => ({ axis, points: sweep.filter((p) => p.axis === axis) }))
    .filter((g) => g.points.length > 1);
  const metrics = ["Placement changes", "CpG calls", "Methylation", "Fragment length"];
  let metric = 0,
    previous = available.some((g) => g.points[0].trim !== 0);
  tabs(controls, "Effect", metrics, (i) => {
    metric = i;
    draw();
  });
  if (!previous)
    tabs(
      controls,
      "Baseline",
      ["No trim", "Previous length"],
      (i) => {
        previous = !!i;
        draw();
      },
      0,
      true,
    );
  const names = ["Gained", "Lost", "Moved"],
    tones = ["blue", "rust", "gray"];
  const key = div(box, "key");
  names.forEach((name, i) => {
    const entry = el(key, "span");
    el(entry, "i", "swatch").style.background = "var(--" + tones[i] + ")";
    entry.append(name);
  });
  const note = el(box, "p", "note");
  const show = workspace(
    box,
    "trim-effect",
    false,
    "small",
    available.length > 2 ? "quad" : "pair",
  );
  function changes({ axis, points }) {
    return points.slice(1).map((point, i) => {
      const from = points[previous ? i : 0];
      const edge = comparisons.find(
        (c) => c.axis === axis && c.to === point.condition && c.from === from.condition,
      );
      const a = conditions[from.condition],
        b = conditions[point.condition];
      const left = lengthSummary(a.placement),
        right = lengthSummary(b.placement);
      return {
        from: from.trim,
        to: point.trim,
        placement: edge.placement,
        values: [
          null,
          calls(b.counts) - calls(a.counts),
          delta(rate(a.counts), rate(b.counts)),
          delta(left.median, right.median),
        ],
        left,
        right,
        a: a.counts,
        b: b.counts,
      };
    });
  }
  function draw() {
    key.hidden = metric !== 0;
    const baseline = previous ? "previous measured length" : "no trim";
    const label = [
      "Placement changes",
      "Change in CpG calls",
      "Change in methylation (percentage points)",
      "Change in median resolved length (bp)",
    ][metric];
    note.textContent = label + " relative to " + baseline + ".";
    const groups = available.map(changes);
    const values = groups
      .flat()
      .flatMap((r) =>
        metric ? [r.values[metric]] : names.map((n) => r.placement[n.toLowerCase()]),
      )
      .filter((v) => v !== null);
    const y = trimAxis(values, metric);
    show(() => {
      if (!values.length) return [];
      return groups.map((rows, j) => {
        const series = metric
          ? [
              bars(
                label,
                rows.map((r) => ({
                  value: r.values[metric],
                  itemStyle: { color: color(r.values[metric] < 0 ? "rust" : "blue") },
                })),
              ),
            ]
          : names.map((name, i) => ({
              ...bars(
                name,
                rows.map((r) => r.placement[name.toLowerCase()]),
                tones[i],
              ),
              barMaxWidth: 14,
              barGap: "15%",
              barCategoryGap: "30%",
            }));
        const title = axes[available[j].axis];
        return {
          title,
          caption: [title, label, "Baseline · " + baseline],
          option: plot({
            small: true,
            zoom: false,
            labels: rows.map((r) => count(r.to)),
            x: "Trim (bp)",
            y,
            series,
            tip: (i) => {
              const r = rows[i];
              const heading = "Trim  " + r.from + " → " + r.to + " bp\n";
              if (!metric)
                return (
                  heading +
                  series.map((s) => s.name + "  " + count(s.data[i])).join("\n") +
                  "\nInput  " +
                  count(report.actual_pairs)
                );
              if (metric === 3)
                return (
                  heading +
                  "Median  " +
                  signed(r.values[3]) +
                  " bp\n" +
                  [r.left, r.right]
                    .map((s) => (s.median ?? "–") + " bp · " + count(s.total) + " fragments")
                    .join("\n")
                );
              return (
                heading +
                "Calls  " +
                signed(r.values[1]) +
                "\nMethylation  " +
                signed(r.values[2], 2) +
                " pp\n" +
                [r.a, r.b]
                  .map(
                    (c) =>
                      count(c.methylated) +
                      " / " +
                      count(calls(c)) +
                      " · " +
                      percent(c.methylated, calls(c)),
                  )
                  .join("\n")
              );
            },
          }),
        };
      });
    });
  }
  draw();
}
// The TSV records exact production argv. Quote every argument that needs shell protection.
function shellQuote(s) {
  return /^[a-zA-Z0-9_./,:=-]+$/.test(s) ? s : "'" + s.replaceAll("'", "'\\''") + "'";
}
async function copyCommand(code, button) {
  try {
    await navigator.clipboard.writeText(code.textContent);
    button.textContent = "Copied";
  } catch {
    const range = document.createRange();
    range.selectNodeContents(code);
    const selection = window.getSelection();
    selection.removeAllRanges();
    selection.addRange(range);
    button.textContent = document.execCommand("copy") ? "Copied" : "Select & copy";
  }
  setTimeout(() => (button.textContent = "Copy"), 1800);
}
function compareSettings() {
  const box = byId("compare"),
    overview = byId("settings");
  // Enhance the static measurements with selectable rows and baseline-dependent changes.
  const hint = overview.querySelector(".note");
  const header = overview.querySelector("thead tr");
  const rows = overview.querySelector("tbody");
  const change = el(header, "th", "", "Change");
  change.scope = "col";
  header.insertBefore(change, header.cells[5]);
  el(header, "th", "", "Change (pp)").scope = "col";
  let from = 0,
    to = comparisons[0]?.to ?? 0;
  const choices = conditions.map((c, i) => [
    i,
    "C" + i + " · Trim " + lengths(c.setting.trim) + " · Ignore " + lengths(c.setting.ignore),
  ]);
  selector(box.querySelector(".head"), "Baseline", choices, from, (i) => {
    from = i;
    draw();
  });
  [...rows.rows].forEach((row, i) => {
    row.insertCell(5);
    row.insertCell();
    const label = row.cells[0].textContent;
    row.cells[0].replaceChildren();
    button(row.cells[0], label);
    row.onclick = () => {
      to = i;
      draw();
    };
  });
  const grid = div(box, "pair");
  const command = div(box, "command");
  const head = div(command, "head");
  const title = el(head, "h3");
  const actions = div(head, "actions");
  el(command, "p", "note", "Replace REF, the read placeholders and OUT with your paths.");
  const code = el(el(command, "pre"), "code");
  const copy = button(actions, "Copy", () => copyCommand(code, copy));
  function draw() {
    const a = conditions[from],
      b = conditions[to];
    hint.textContent =
      "Changes are relative to C" +
      from +
      ". Select a row to compare settings and get its command.";
    box.querySelector("h2").textContent = "C" + to + " compared with C" + from;
    title.textContent = "Command for C" + to;
    [...rows.rows].forEach((row, i) => {
      const c = conditions[i].counts;
      row.cells[5].textContent = i === from ? "–" : signed(calls(c) - calls(a.counts));
      row.cells[7].textContent = i === from ? "–" : signed(delta(rate(a.counts), rate(c)), 2);
      row.classList.toggle("selected", i === to);
      row.querySelector("button").setAttribute("aria-pressed", i === to);
    });
    grid.replaceChildren();
    const totals = div(grid);
    el(totals, "h3", "", "Counts");
    const metrics = [
      ["Mapped", (c) => diagnostics(c.placement).mapped],
      ["Callable CpGs", (c) => c.counts.sites],
      ["CpG calls", (c) => calls(c.counts)],
      ["Methylation", (c) => rate(c.counts)],
      ["NoCall", (c) => c.counts.no_calls],
    ];
    table(
      totals,
      ["Metric", "C" + from, "C" + to, "Change"],
      metrics.map(([label, get]) => {
        const left = get(a),
          right = get(b),
          pct = label === "Methylation";
        const fmt = (n) => (n === null ? "–" : pct ? n.toFixed(2) + "%" : count(n));
        const change = delta(left, right);
        return [
          label,
          fmt(left),
          fmt(right),
          signed(change, pct ? 2 : 0) + (pct && change !== null ? " pp" : ""),
        ];
      }),
    );
    const changes = div(grid);
    el(changes, "h3", "", "Call transitions");
    // Only the requested sweep and named comparisons have call journals.
    const edge = comparisons.find(
      (c) => (c.from === from && c.to === to) || (c.from === to && c.to === from),
    );
    if (edge || from === to) {
      const d = edge?.molecular;
      const reverse = edge && edge.from !== from;
      const transition = (i, j) => (d ? (reverse ? d.transitions[j][i] : d.transitions[i][j]) : 0);
      const unmatched = [d?.left_unmatched_groups ?? 0, d?.right_unmatched_groups ?? 0];
      if (reverse) unmatched.reverse();
      table(
        changes,
        ["Transition", "Count"],
        [
          ["M → U", count(transition(0, 1))],
          ["U → M", count(transition(1, 0))],
          ["M / U → NoCall", count(transition(0, 2) + transition(1, 2))],
          ["NoCall → M / U", count(transition(2, 0) + transition(2, 1))],
          ["Unmatched groups · baseline / candidate", unmatched.map(count).join(" / ")],
        ],
      );
    } else
      el(
        changes,
        "p",
        "",
        "Transitions were not measured for this pair. See calibrate-changes.tsv for the available comparisons.",
      );
    code.textContent = b.run_argv.map(shellQuote).join(" ");
  }
  draw();
}
function renderReport() {
  endDiagnostics();
  compareSettings();
  if (byId("effect")) trimming();
}
