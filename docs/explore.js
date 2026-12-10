"use strict";

const labels = {
  CID: "RESONANCE-CID",
  RM_continuous: "Continuous residual minimization",
  RM_grid: "Grid residual minimization",
  BMU: "Bayesian updating",
  EDMF_bonferroni: "Bonferroni EDMF",
  EDMF_joint: "Joint EDMF",
};
const categories = ["correct", "wrong", "abstain", "reject"];
const byId = (name) => document.getElementById(name);

async function loadResults() {
  try {
    const response = await fetch("results.json");
    if (!response.ok) throw new Error("Results unavailable");
    const evidence = await response.json();
    function render() {
      const key = ["topology", "law", "acquisition"].map((id) => byId(id).value).join("/");
      const rows = evidence[key];
      byId("sample").textContent = rows.CID.n + " matched in-domain observations per method. Counts: correct / wrong / abstain / reject.";
      const target = byId("bars");
      target.replaceChildren();
      for (const [method, label] of Object.entries(labels)) {
        const result = rows[method];
        const row = document.createElement("div");
        row.className = "bar-row";
        const head = document.createElement("div");
        head.className = "bar-label";
        const name = document.createElement("strong");
        name.textContent = label;
        const counts = document.createElement("span");
        counts.textContent = categories.map((category) => result[category]).join(" / ");
        head.append(name, counts);
        const bar = document.createElement("div");
        bar.className = "bar";
        bar.setAttribute("aria-label", categories.map((category) => result[category] + " " + category).join(", "));
        for (const category of categories) {
          const segment = document.createElement("div");
          segment.className = category;
          segment.style.width = 100 * result[category] / result.n + "%";
          segment.title = category + ": " + result[category];
          bar.append(segment);
        }
        row.append(head, bar);
        target.append(row);
      }
    }
    for (const id of ["topology", "law", "acquisition"]) byId(id).addEventListener("change", render);
    render();
  } catch (error) {
    byId("sample").textContent = "Interactive data unavailable; see the static results figure in the repository.";
  }
}

function drawIntervals() {
  const error = Number(byId("width").value);
  byId("width-value").textContent = error.toFixed(2);
  const first = [0.9 - error, 1.5 + error];
  const second = [2.5 - error, 3.1 + error];
  const gap = second[0] - first[1];
  byId("overlap").textContent = gap > 1e-10
    ? "Separated in this example. Gap: " + gap.toFixed(2)
    : "The intervals share a reading; this example cannot guarantee discrimination.";
  const svg = byId("interval-plot");
  svg.replaceChildren();
  const ns = "http://www.w3.org/2000/svg";
  const x = (value) => 42 + (value + 0.5) * 107;
  function element(tag, props, content) {
    const node = document.createElementNS(ns, tag);
    for (const [key, value] of Object.entries(props)) node.setAttribute(key, value);
    if (content !== undefined) node.textContent = content;
    svg.append(node);
  }
  element("line", { x1: 20, y1: 160, x2: 555, y2: 160, stroke: "#a3b4be" });
  for (const value of [0, 1, 2, 3, 4]) element("text", { x: x(value), y: 180, "text-anchor": "middle", fill: "#526675", "font-size": 12 }, value);
  for (const [interval, y, color, name] of [[first, 55, "#246a73", "Healthy"], [second, 115, "#b47436", "Modified"]]) {
    element("text", { x: 25, y: y - 10, fill: "#172f40", "font-size": 14 }, name);
    element("rect", { x: x(interval[0]), y, width: x(interval[1])-x(interval[0]), height: 17, rx: 4, fill: color });
  }
}
byId("width").addEventListener("input", drawIntervals);
drawIntervals();
loadResults();
