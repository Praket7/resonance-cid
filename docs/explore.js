"use strict";

const labels = {
  CID: "RESONANCE CID",
  RM_continuous: "Continuous residual minimization",
  RM_grid: "Grid residual minimization",
  BMU: "Bayesian updating",
  EDMF_bonferroni: "Bonferroni EDMF",
  EDMF_joint: "Joint EDMF",
};
const categories = ["correct", "wrong", "abstain", "reject"];
const byId = (name) => document.getElementById(name);
const reduceMotion = matchMedia("(prefers-reduced-motion: reduce)");

function setupMotion() {
  const reveals = document.querySelectorAll(".reveal");
  if (!document.documentElement.dataset.motionLibrary && "IntersectionObserver" in window && !reduceMotion.matches) {
    const observer = new IntersectionObserver((entries) => {
      for (const entry of entries) {
        if (!entry.isIntersecting) continue;
        entry.target.classList.remove("motion-pending");
        entry.target.classList.add("is-visible");
        observer.unobserve(entry.target);
      }
    }, { threshold: 0.06 });
    for (const item of reveals) {
      item.classList.add("motion-pending");
      observer.observe(item);
    }
    reduceMotion.addEventListener("change", (event) => {
      if (!event.matches) return;
      observer.disconnect();
      for (const item of reveals) item.classList.remove("motion-pending");
    });
  }

  const links = [...document.querySelectorAll('nav a[href^="#"]')];
  const sections = links.map((link) => byId(link.hash.slice(1)));
  const progress = document.querySelector(".reading-progress");
  let scheduled = false;
  function update() {
    scheduled = false;
    const max = document.documentElement.scrollHeight - innerHeight;
    progress.style.transform = "scaleX(" + (max > 0 ? scrollY / max : 0) + ")";
    const offset = document.querySelector(".site-header").offsetHeight + 36;
    let active = -1;
    sections.forEach((section, index) => {
      if (section.getBoundingClientRect().top <= offset) active = index;
    });
    links.forEach((link, index) => {
      if (index === active) link.setAttribute("aria-current", "location");
      else link.removeAttribute("aria-current");
    });
  }
  function schedule() {
    if (scheduled) return;
    scheduled = true;
    requestAnimationFrame(update);
  }
  addEventListener("scroll", schedule, { passive: true });
  addEventListener("resize", schedule);
  update();
}

async function loadResults() {
  const target = byId("bars");
  try {
    const response = await fetch("results.json");
    if (!response.ok) throw new Error("Results unavailable");
    const evidence = await response.json();
    const elements = new Map();

    for (const [method, label] of Object.entries(labels)) {
      const row = document.createElement("div");
      row.className = "bar-row";
      const head = document.createElement("div");
      head.className = "bar-label";
      const name = document.createElement("strong");
      name.textContent = label;
      const counts = document.createElement("span");
      head.append(name, counts);
      const bar = document.createElement("div");
      bar.className = "bar";
      bar.setAttribute("role", "img");
      const segments = categories.map((category) => {
        const segment = document.createElement("div");
        segment.className = category;
        bar.append(segment);
        return segment;
      });
      row.append(head, bar);
      target.append(row);
      elements.set(method, { counts, bar, segments });
    }

    function render() {
      const key = ["topology", "law", "acquisition"].map((id) => byId(id).value).join("/");
      const rows = evidence[key];
      byId("sample").textContent = rows.CID.n + " matched observations within the admitted model domain per method. Counts are listed in legend order.";
      for (const [method, parts] of elements) {
        const result = rows[method];
        parts.counts.textContent = categories.map((category) => result[category]).join(" · ");
        parts.bar.setAttribute("aria-label", categories.map((category) => result[category] + " " + category).join(", "));
        categories.forEach((category, index) => {
          const segment = parts.segments[index];
          segment.style.width = 100 * result[category] / result.n + "%";
          segment.title = result[category] + " " + category;
        });
      }
    }
    for (const id of ["topology", "law", "acquisition"]) {
      byId(id).addEventListener("change", render);
    }
    render();
  } catch (error) {
    byId("sample").textContent = "Interactive data is unavailable. The static results figure is available in the repository.";
    const image = document.createElement("img");
    image.className = "diagram";
    image.src = "assets/results.svg";
    image.alt = "Static qualification results";
    target.replaceChildren(image);
  }
}

function setupIntervals() {
  const svg = byId("interval-plot");
  const ns = "http://www.w3.org/2000/svg";
  const x = (value) => 42 + (value + 0.5) * 107;
  function element(tag, props, content) {
    const node = document.createElementNS(ns, tag);
    for (const [key, value] of Object.entries(props)) node.setAttribute(key, value);
    if (content !== undefined) node.textContent = content;
    svg.append(node);
    return node;
  }
  element("line", { x1: 20, y1: 160, x2: 555, y2: 160, stroke: "#a3b4be" });
  for (const value of [0, 1, 2, 3, 4]) {
    element("text", { x: x(value), y: 180, "text-anchor": "middle", fill: "#526675", "font-size": 12 }, value);
  }
  const common = element("rect", { y: 38, height: 105, rx: 4, fill: "#b47436", opacity: 0, class: "interval-region" });
  const bars = [[55, "#246a73", "Healthy"], [115, "#b47436", "Modified"]].map(([y, color, name]) => {
    element("text", { x: 25, y: y - 10, fill: "#172f40", "font-size": 14 }, name);
    return element("rect", { y, height: 17, rx: 4, fill: color });
  });

  function draw() {
    const error = Number(byId("width").value);
    byId("width-value").textContent = error.toFixed(2);
    const intervals = [[0.9 - error, 1.5 + error], [2.5 - error, 3.1 + error]];
    const gap = intervals[1][0] - intervals[0][1];
    const status = byId("overlap");
    const separated = gap > 1e-10;
    status.dataset.state = separated ? "separated" : "overlap";
    status.textContent = separated
      ? "The sets are separated by a gap of " + gap.toFixed(2) + "."
      : "The intervals share a reading, so discrimination cannot be guaranteed in this example.";
    intervals.forEach(([lower, upper], index) => {
      bars[index].setAttribute("x", x(lower));
      bars[index].setAttribute("width", x(upper) - x(lower));
    });
    common.setAttribute("x", x(intervals[1][0]));
    common.setAttribute("width", Math.max(separated ? 0 : 1.5, -gap * 107));
    common.setAttribute("opacity", separated ? 0 : .18);
  }
  byId("width").addEventListener("input", draw);
  draw();
}

setupMotion();
setupIntervals();
loadResults();
