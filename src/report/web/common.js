const byId = (id) => document.getElementById(id);
const report = JSON.parse(byId("citlali-report-data").textContent);
const colors = ["blue", "teal", "amber", "rose", "purple", "slate"];
const color = (name) =>
  getComputedStyle(document.documentElement)
    .getPropertyValue("--" + name)
    .trim();
const number = new Intl.NumberFormat("en-US");
const count = (n) => number.format(n);
const sum = (values) => values.reduce((a, b) => a + b, 0);
const ratio = (n, d) => (d ? (100 * n) / d : null);
const percent = (n, d, digits = 2) => (d ? ratio(n, d).toFixed(digits) + "%" : "—");
const maximum = (values) => values.reduce((max, n) => Math.max(max, n ?? 0), 0);

function el(parent, tag, cls = "", text) {
  const item = document.createElement(tag);
  if (cls) item.className = cls;
  if (text !== undefined) item.textContent = text;
  parent.append(item);
  return item;
}
const div = (parent, cls) => el(parent, "div", cls);
function button(parent, label, action) {
  const item = el(parent, "button", "", label);
  item.type = "button";
  item.onclick = action;
  return item;
}
function tabs(parent, name, labels, select, initial = 0) {
  const group = div(parent, "tabs");
  group.setAttribute("role", "group");
  group.setAttribute("aria-label", name);
  const mark = (i) =>
    Array.from(group.children).forEach((b, j) => b.setAttribute("aria-pressed", i === j));
  labels.forEach((label, i) =>
    button(group, label, () => {
      mark(i);
      select(i);
    }),
  );
  mark(initial);
  return group;
}
function card(parent, title, cls = "") {
  const box = div(parent, "card " + cls);
  const head = div(box, "head");
  el(head, "h3", "", title);
  return box;
}
function table(parent, head, rows) {
  const grid = el(div(parent, "scroll"), "table", "num");
  const row = el(el(grid, "thead"), "tr");
  head.forEach((name) => el(row, "th", "", name));
  const body = el(grid, "tbody");
  for (const cells of rows) {
    const tr = el(body, "tr");
    cells.forEach((cell, i) => el(tr, i ? "td" : "th", "", cell));
  }
  return body;
}
function startReport() {
  const sections = [...document.querySelectorAll("main > [data-nav]")];
  const links = sections.map((section) => {
    const a = el(byId("links"), "a", "", section.dataset.nav);
    a.href = "#" + section.id;
    a.onclick = () => {
      if (section.id === "details") section.querySelector("details").open = true;
    };
    return a;
  });
  const highlight = () => {
    const end = window.scrollY + innerHeight >= document.documentElement.scrollHeight - 2;
    const index = end
      ? sections.length - 1
      : Math.max(
          0,
          sections.findLastIndex((s) => s.getBoundingClientRect().top <= 100),
        );
    links.forEach((a, i) => {
      if (i !== index) a.removeAttribute("aria-current");
      else if (!a.hasAttribute("aria-current")) {
        a.setAttribute("aria-current", "location");
        if (innerWidth < 1100)
          byId("links").scrollLeft = a.offsetLeft - byId("links").offsetLeft - 6;
      }
    });
  };
  window.addEventListener("scroll", highlight, { passive: true });
  const theme = (dark) => {
    document.documentElement.classList.toggle("dark", dark);
    for (const update of repaints) update();
  };
  const system = matchMedia("(prefers-color-scheme: dark)");
  let manual = false;
  theme(system.matches);
  const appearance = tabs(
    byId("theme"),
    "Appearance",
    ["Light", "Dark"],
    (i) => {
      manual = true;
      theme(!!i);
    },
    Number(system.matches),
  );
  system.addEventListener("change", ({ matches }) => {
    if (manual) return;
    theme(matches);
    [...appearance.children].forEach((b, i) => b.setAttribute("aria-pressed", !!i === matches));
  });
  let wasDark;
  window.addEventListener("beforeprint", () => {
    wasDark = document.documentElement.classList.contains("dark");
    theme(false);
  });
  window.addEventListener("afterprint", () => theme(wasDark));
  renderReport();
  highlight();
}
