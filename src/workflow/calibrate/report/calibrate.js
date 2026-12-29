const { placements, conditions, comparisons, paired, sweep } = report;
const axes = ["R1 5′", "R2 5′", "R1 3′", "R2 3′"];
const mates = paired ? ["R1", "R2"] : ["R1"];
const axisIndices = paired ? [0, 1, 2, 3] : [0, 2];
const lengths = (v) =>
  paired ? v[0] + "," + v[1] + " / " + v[2] + "," + v[3] : v[0] + " / " + v[2];
const placementLabel = (p, i) => "P" + i + " · Trim 5′ / 3′   " + lengths(p.trim);
const diagnostics = (i) => placements[i].diagnostics;
const calls = (c) => c.methylated + c.unmethylated;
const rate = (c) => ratio(c.methylated, calls(c));
const delta = (a, b) => (a === null || b === null ? null : b - a);
const signed = (n, places = 0) =>
  n === null ? "—" : (n > 0 ? "+" : "") + (places ? n.toFixed(places) : count(n));

function selector(parent, label, choices, initial, change) {
  const select = el(el(parent, "label", "", label), "select");
  choices.forEach(([value, name]) => (el(select, "option", "", name).value = value));
  select.value = initial;
  select.onchange = () => change(Number(select.value));
  return select;
}
function endDiagnostics() {
  const grid = byId("strands").querySelector(".grid");
  const balanceA = strandBalance(grid, "Placement A");
  const balanceB = strandBalance(grid, "Placement B");
  const box = card(byId("diagnostics"), "Read ends before additional ignore", "tall");
  const metrics = div(box, "controls");
  const placementsBar = div(metrics, "row");
  const controls = div(box, "controls");
  const note = el(box, "p", "note");
  const show = workspace(box, "end-diagnostics");
  const choices = placements.map((p, i) => [i, placementLabel(p, i)]);
  const ends = ["5p", "ordinary-3p", "read-through-3p"];
  let a = Math.max(
      0,
      placements.findIndex((p) => p.trim.every((n) => n === 0)),
    ),
    b = -1;
  let metric = 0,
    full = 0,
    mate = 0,
    end = 0,
    rawEnd = 0,
    context = 0;
  selector(placementsBar, "Placement A", choices, a, (i) => {
    a = i;
    updateBalance();
    draw();
  });
  if (choices.length > 1)
    selector(placementsBar, "Compare B", [[-1, "Off"], ...choices], b, (i) => {
      b = i;
      updateBalance();
      draw();
    });
  selector(
    metrics,
    "Metric",
    ["M-bias", "Base composition", "Mean quality", "Clipping", "Mismatches"].map((name, i) => [
      i,
      name,
    ]),
    0,
    (i) => {
      metric = i;
      draw();
    },
  );
  if (paired)
    tabs(controls, "Mate", mates, (i) => {
      mate = i;
      draw();
    });
  const endNames = ["5′", "Ordinary 3′", "Read-through 3′"];
  const aligned = tabs(controls, "Aligned end", endNames, (i) => {
    end = i;
    draw();
  });
  const raw = tabs(controls, "Raw end", ["Raw 5′", "Raw 3′"], (i) => {
    rawEnd = i;
    draw();
  });
  const contexts = tabs(controls, "Context", ["CpG", "CHG", "CHH"], (i) => {
    context = i;
    draw();
  });
  const scale = tabs(controls, "Y scale", ["Auto", "0–100%"], (i) => {
    full = i;
    draw();
  });
  function updateBalance() {
    grid.classList.toggle("single", b < 0);
    balanceA(diagnostics(a).bisulfite_strands, placementLabel(placements[a], a) + " · ");
    balanceB(
      b < 0 ? null : diagnostics(b).bisulfite_strands,
      b < 0 ? "" : placementLabel(placements[b], b) + " · ",
    );
  }
  function draw() {
    const input = metric === 1 || metric === 2;
    placementsBar.hidden = input;
    scale.hidden = input;
    raw.hidden = !input;
    aligned.hidden = input;
    contexts.hidden = metric !== 0;
    const key = input ? (rawEnd ? "raw-3p" : "5p") : ends[end];
    const x = key === "5p" ? "Position from 5′ end (bp)" : "Distance from 3′ end (bp)";
    const cycles = (i) =>
      diagnostics(i).cycles.filter((c) => c.mate === mates[mate] && c.end === key);
    if (input) {
      const rows = cycles(0);
      note.textContent = "Raw " + mates[mate] + " input shared by every placement";
      show(() =>
        rows.length
          ? [
              {
                caption: [mates[mate] + (rawEnd ? " · Raw 3′" : " · Raw 5′")],
                option: rawCycles(rows, metric === 2, x),
              },
            ]
          : [],
      );
      return;
    }
    const methylation = metric === 0;
    const unit = methylation ? "M + U" : metric === 3 ? "Eligible" : "Compared";
    const y = methylation ? "Methylation (%)" : metric === 3 ? "Clipped (%)" : "Mismatches (%)";
    note.textContent = "Line · " + y + "     /     Bars · " + unit + " observations";
    const panels = (b < 0 ? [a] : [a, b]).map((id, j) => ({
      title: (j ? "B" : "A") + " · P" + id + " · " + mates[mate],
      caption: [
        (j ? "B" : "A") +
          " · P" +
          id +
          " · " +
          mates[mate] +
          " · " +
          endNames[end] +
          (methylation ? " · " + ["CpG", "CHG", "CHH"][context] : ""),
      ],
      rows: !diagnostics(id).mapped
        ? []
        : cycles(id).map((c) => {
            if (metric === 3) return { n: c.clipped, total: c.clip_eligible };
            if (metric === 4) return { n: c.mismatches, total: c.compared };
            const [m, u] = c.methylation[context];
            return { n: m, total: m + u };
          }),
    }));
    show(() => profiles(panels, x, y, unit, methylation, full));
  }
  updateBalance();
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
function trimming() {
  const box = card(byId("effect"), "Changes across measured trim lengths", "tall");
  const controls = div(box, "controls");
  const baseline = div(controls);
  const available = [...new Set(comparisons.map((c) => c.axis).filter((i) => i !== null))];
  let selected = available[0],
    previous = false,
    metric = 0;
  selector(
    controls,
    "End",
    available.map((i) => [i, axes[i]]),
    selected,
    (i) => {
      selected = i;
      chooseBaseline();
    },
  );
  controls.append(baseline);
  tabs(
    div(box, "controls"),
    "Effect",
    ["Mapping changes", "CpG calls & methylation", "Fragment length"],
    (i) => {
      metric = i;
      draw();
    },
  );
  const note = el(box, "p", "note");
  const show = workspace(box, "trim-effect");
  const points = () => sweep.filter((s) => s.axis === selected);
  function chooseBaseline() {
    const zero = points()[0].trim === 0;
    previous = !zero;
    baseline.replaceChildren();
    if (zero)
      tabs(baseline, "Comparison baseline", ["Zero trim", "Previous measured"], (i) => {
        previous = !!i;
        draw();
      });
    else el(baseline, "p", "", "Previous measured");
    draw();
  }
  function draw() {
    const measured = points();
    const rows = measured.slice(1).map((point, i) => {
      const from = measured[previous ? i : 0];
      const edge = comparisons.find(
        (c) => c.axis === selected && c.to === point.condition && c.from === from.condition,
      );
      const a = conditions[from.condition],
        b = conditions[point.condition];
      const left = lengthSummary(a.placement),
        right = lengthSummary(b.placement);
      return {
        from: from.trim,
        to: point.trim,
        placement: edge.placement,
        calls: calls(b.counts) - calls(a.counts),
        pct: delta(rate(a.counts), rate(b.counts)),
        left,
        right,
        bp: delta(left.median, right.median),
        a: a.counts,
        b: b.counts,
      };
    });
    note.textContent = [
      "Gained, lost and moved placements on the same input prefix.",
      "Change in CpG calls and methylation percentage points.",
      "Change in median length among mapped fragments with known physical length.",
    ][metric];
    show(() => {
      const labels = rows.map((r) => r.to);
      const mapping = metric === 0;
      const y = axis(
        mapping ? (paired ? "Pairs" : "Reads") : metric === 1 ? "Δ calls" : "Δ median (bp)",
        undefined,
        true,
      );
      const right = metric === 1 ? axis("Δ methylation (pp)") : null;
      if (!mapping) y.min = undefined;
      if (right) {
        right.min = undefined;
        right.splitLine = { show: false };
      }
      const series = mapping
        ? ["Gained", "Lost", "Moved"].map((name, i) =>
            bars(
              name,
              rows.map((r) => r.placement[name.toLowerCase()]),
              ["teal", "amber", "purple"][i],
            ),
          )
        : metric === 1
          ? [
              bars(
                "Δ CpG calls",
                rows.map((r) => r.calls),
                "bars",
              ),
              {
                ...line(
                  "Δ methylation",
                  rows.map((r) => r.pct),
                ),
                yAxisIndex: 1,
                showSymbol: true,
                symbolSize: 8,
              },
            ]
          : [
              bars(
                "Δ median",
                rows.map((r) => r.bp),
                "teal",
              ),
            ];
      if (mapping)
        for (const item of series) {
          item.label = {
            show: true,
            position: "top",
            color: color("ink"),
            formatter: (p) => (p.value === 0 ? "0" : ""),
          };
        }
      return [
        {
          option: plot({
            labels,
            x: axes[selected] + " trim (bp)",
            y,
            right,
            legend: metric !== 2,
            series,
            tip: (i) => {
              const r = rows[i];
              const title = "Trim  " + r.from + " → " + r.to + " bp\n";
              if (mapping)
                return (
                  title +
                  series.map((s) => s.name + "  " + count(s.data[i])).join("\n") +
                  "\nInput  " +
                  count(report.actual_pairs)
                );
              if (metric === 1)
                return (
                  title +
                  "Δ calls  " +
                  signed(r.calls) +
                  "\nΔ methylation  " +
                  signed(r.pct, 3) +
                  " pp\n" +
                  [r.a, r.b]
                    .map(
                      (c) =>
                        count(c.methylated) +
                        " / " +
                        count(calls(c)) +
                        "  ·  " +
                        percent(c.methylated, calls(c)),
                    )
                    .join("\n")
                );
              return (
                title +
                "Δ median  " +
                signed(r.bp) +
                " bp\n" +
                [r.left, r.right]
                  .map((s) => (s.median ?? "—") + " bp  ·  " + count(s.total) + " fragments")
                  .join("\n")
              );
            },
          }),
        },
      ];
    });
  }
  chooseBaseline();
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
  const box = card(byId("compare"), "Setting differences");
  const overview = div(byId("settings"), "card overview");
  const hint = div(overview, "head");
  el(
    hint,
    "p",
    "note",
    "Select a candidate row · " +
      (paired ? "R1,R2 in bp" : "Lengths in bp") +
      " · Changes from baseline",
  );
  el(hint, "a", "", "Comparison & command ↓").href = "#compare";
  const rows = table(
    overview,
    [
      "Setting",
      "Trim 5′ / 3′",
      "Ignore 5′ / 3′",
      "Mapped",
      "CpG calls",
      "Methylation",
      "Δ calls",
      "Δ pp",
    ],
    conditions.map((c, i) => [
      c.names.join(", ") || "C" + i,
      lengths(c.setting.trim),
      lengths(c.setting.ignore),
      count(diagnostics(c.placement).mapped),
      count(calls(c.counts)),
      percent(c.counts.methylated, calls(c.counts), 3),
      "",
      "",
    ]),
  );
  const choices = conditions.map((c, i) => [
    i,
    "C" + i + " · Trim " + lengths(c.setting.trim) + " · Ignore " + lengths(c.setting.ignore),
  ]);
  const controls = div(box, "controls");
  let from = comparisons[0]?.from ?? 0,
    to = comparisons[0]?.to ?? 0;
  selector(controls, "Baseline", choices, from, (i) => {
    from = i;
    draw();
  });
  const candidate = selector(controls, "Candidate", choices, to, (i) => {
    to = i;
    draw();
  });
  [...rows.rows].forEach((row, i) => {
    const label = row.cells[0].textContent;
    row.cells[0].replaceChildren();
    button(row.cells[0], label);
    row.onclick = () => {
      to = i;
      candidate.value = i;
      draw();
    };
  });
  const content = div(box);
  const command = card(byId("compare"), "Production command");
  const actions = div(command.querySelector(".head"), "actions");
  el(command, "p", "", "Replace REF, the input read placeholders and OUT with your paths.");
  const code = el(el(command, "pre"), "code");
  const copy = button(actions, "Copy", () => copyCommand(code, copy));
  function draw() {
    const a = conditions[from],
      b = conditions[to];
    [...rows.rows].forEach((row, i) => {
      const c = conditions[i].counts;
      row.cells[6].textContent = signed(calls(c) - calls(a.counts));
      row.cells[7].textContent = signed(delta(rate(a.counts), rate(c)), 3);
      row.classList.toggle("changed", i === to);
      row.querySelector("button").setAttribute("aria-pressed", i === to);
      row.cells[0].classList.toggle("baseline", i === from);
    });
    content.replaceChildren();
    const matrix = table(
      content,
      ["End", "Baseline trim", "Candidate trim", "Baseline ignore", "Candidate ignore"],
      axisIndices.map((i) => [
        axes[i],
        a.setting.trim[i],
        b.setting.trim[i],
        a.setting.ignore[i],
        b.setting.ignore[i],
      ]),
    );
    for (const row of matrix.rows)
      for (const i of [2, 4])
        if (row.cells[i - 1].textContent !== row.cells[i].textContent)
          row.cells[i].className = "changed";
    const grid = div(content, "grid");
    const totals = div(grid);
    el(totals, "h4", "", "Counts and rates");
    const metrics = [
      ["Mapped", (c) => diagnostics(c.placement).mapped],
      ["Callable CpGs", (c) => c.counts.sites],
      ["CpG calls", (c) => calls(c.counts)],
      ["Methylation", (c) => rate(c.counts)],
      ["NoCall", (c) => c.counts.no_calls],
    ];
    table(
      totals,
      ["Metric", "Baseline", "Candidate", "Change"],
      metrics.map(([label, get]) => {
        const left = get(a),
          right = get(b),
          pct = label === "Methylation";
        const fmt = (n) => (n === null ? "—" : pct ? n.toFixed(3) + "%" : count(n));
        const change = delta(left, right);
        return [
          label,
          fmt(left),
          fmt(right),
          signed(change, pct ? 3 : 0) + (pct && change !== null ? " pp" : ""),
        ];
      }),
    );
    const changes = div(grid);
    el(changes, "h4", "", "Matched calls and unmatched groups");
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
  if (byId("effect")) trimming();
  compareSettings();
  table(
    byId("placement-table"),
    [
      "Placement",
      "Trim 5′ / 3′",
      "Mapped",
      "Unmapped",
      "No template reads",
      "Known length",
      "Separated",
      "Unresolved",
    ],
    placements.map((p, i) => {
      const d = p.diagnostics;
      return [
        "P" + i,
        lengths(p.trim),
        ...[
          d.mapped,
          d.unmapped,
          d.no_template_reads,
          sum(Object.values(d.lengths.known)),
          d.lengths.separated,
          d.lengths.unresolved,
        ].map(count),
      ];
    }),
  );
}
