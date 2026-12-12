"""Dependency-free, publication-readable SVG maps; no interpolated untested regions."""

from pathlib import Path
from html import escape
import json, gzip

P = Path(__file__).resolve().parent
OUT = P.parents[1] / "publication/Stage44B5"


def read(name):
    p = P / name
    with gzip.open(p, "rt") if p.suffix == ".gz" else p.open() as f:
        return json.load(f)


class Figure:
    def __init__(self, w, h, title, desc):
        self.w = w
        self.h = h
        self.lines = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img"><title>{escape(title)}</title><desc>{escape(desc)}</desc><rect width="100%" height="100%" fill="white"/>'
        ]

    def text(self, x, y, t, size=12, weight="normal", anchor="start", fill="#161616"):
        self.lines.append(
            f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{fill}">{escape(str(t))}</text>'
        )

    def rect(self, x, y, w, h, fill, stroke="#b4b4b4"):
        self.lines.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width=".7"/>'
        )

    def line(self, x, y, a, b, stroke="#444444"):
        self.lines.append(
            f'<path d="M{x} {y} L{a} {b}" stroke="{stroke}" fill="none"/>'
        )

    def save(self, name):
        (OUT / name).write_text("\n".join(self.lines + ["</svg>"]) + "\n")


def structural():
    d = read("structural.json.gz")
    cells = {(r["n"], r["profile"], r["width"], r["design"]): r for r in d["cells"]}
    widths = ("0", "1/4", "1/2", "1", "2", "4")
    names = ("empty", "tip_F_w", "tip_FM_w", "force_all_w", "force_all", "full")
    labels = ("None", "Tip F", "Tip F/M", "All F defl.", "All F + rot.", "Full")
    f = Figure(
        1130,
        720,
        "Exact mechanical applicability map",
        "Each cell gives number of separated damage sites / total. Solid dark cells certify every site. Light cells contain a verified collision. No interpolation.",
    )
    f.text(30, 36, "Exact observability across uncertainty widths", 23, "bold")
    f.text(
        30,
        61,
        "Broad support mechanics; 2–4 segments; all single-site loss hypotheses; exact rational certificates",
        13,
    )
    for k, profile in enumerate(("independent", "common", "calibration")):
        for j, n in enumerate((2, 3, 4)):
            x = 120 + 350 * j
            y = 101 + 190 * k
            f.text(x + 144, y - 12, f"{n} segments · {profile}", 13, "bold", "middle")
            for i, t in enumerate(widths):
                f.text(x + 24 + 48 * i, y + 12, t, 11, anchor="middle")
            for a, name in enumerate(names):
                if j == 0:
                    f.text(x - 7, y + 32 + 24 * a, labels[a], 11, anchor="end")
                for i, t in enumerate(widths):
                    r = cells[n, profile, t, name]
                    status = r["status"]
                    fill = (
                        "#242424"
                        if status == "CERTIFIED"
                        else "#f4f4f4"
                        if status == "AMBIGUOUS"
                        else "#dedede"
                    )
                    f.rect(x + 48 * i, y + 17 + 24 * a, 48, 24, fill)
                    f.text(
                        x + 24 + 48 * i,
                        y + 33 + 24 * a,
                        f"{r['separated']}/{n}" + (" ?" if r["unknown"] else ""),
                        11,
                        anchor="middle",
                        fill="white" if status == "CERTIFIED" else "#111111",
                    )
    f.rect(35, 683, 20, 14, "#242424")
    f.text(62, 694, "All sites certified", 12)
    f.rect(240, 683, 20, 14, "#f4f4f4")
    f.text(267, 694, "At least one genuine collision", 12)
    f.rect(520, 683, 20, 14, "#dedede")
    f.text(547, 694, "Unresolved (if present)", 12)
    f.text(1110, 694, "Width multiplier (dimensionless)", 11, anchor="end")
    f.save("structural_applicability.svg")


def statistical():
    d = read("maps.json.gz")
    methods = (
        "RM_continuous",
        "RM_grid",
        "BMU",
        "BMU_bias_prior",
        "EDMF_sidak",
        "EDMF_bonferroni",
        "EDMF_joint",
        "CID",
        "CID_outer_box",
    )
    names = (
        "Continuous RM",
        "Grid RM",
        "BMU",
        "Bias-prior BMU",
        "Sidak EDMF",
        "Bonferroni EDMF",
        "Joint EDMF",
        "CID",
        "CID outer box",
    )
    f = Figure(
        1120,
        570,
        "Selective classification evidence",
        "Observed correct and wrong issuance with abstention and rejection. Pooled by law and acquisition, 180 in-domain episodes per cell. Asterisk denotes meeting descriptive risk/coverage screen, not certification.",
    )
    f.text(25, 34, "Observed decision outcomes and applicability screen", 23, "bold")
    f.text(
        25,
        57,
        "Matched models · 180 in-domain episodes per column · correct / wrong / abstain / reject",
        13,
    )
    for col, (family, design) in enumerate(
        (f, d)
        for f in ("bounded", "gaussian")
        for d in ("tip_FM_w", "force_all", "full")
    ):
        x = 190 + 150 * col
        f.text(x + 66, 91, family.title(), 14, "bold", "middle")
        f.text(
            x + 66,
            111,
            {"tip_FM_w": "Tip F/M", "force_all": "Force all", "full": "Full"}[design],
            12,
            anchor="middle",
        )
        for j, (m, label) in enumerate(zip(methods, names)):
            y = 128 + j * 42
            if col == 0:
                f.text(180, y + 23, label, 12, anchor="end")
            key = f"all/all/{family}/{design}/matched/in_domain/{m}"
            if key not in d:
                f.text(x + 66, y + 23, "N/A", 12, anchor="middle")
                continue
            r = d[key]
            counts = r["decision_counts"]
            last = x
            for tag, color in (
                ("correct", "#3d3d3d"),
                ("wrong", "#a34b34"),
                ("abstain", "#d9d9d9"),
                ("reject", "#8f8f8f"),
            ):
                w = 132 * counts[tag] / r["episodes"]
                if w:
                    f.rect(last, y + 2, w, 15, color, color)
                last += w
            mark = (
                " *"
                if r["selective_screen"] == "MEETS_SCREEN"
                else " ?"
                if r["selective_screen"] == "INSUFFICIENT"
                else ""
            )
            f.text(
                x + 66,
                y + 32,
                "/".join(
                    str(counts[t]) for t in ("correct", "wrong", "abstain", "reject")
                )
                + mark,
                10,
                anchor="middle",
            )
    for i, (label, color) in enumerate(
        (
            ("Correct", "#3d3d3d"),
            ("Wrong", "#a34b34"),
            ("Abstain", "#d9d9d9"),
            ("Reject", "#8f8f8f"),
        )
    ):
        x = 35 + i * 145
        f.rect(x, 518, 17, 13, color, color)
        f.text(x + 24, 529, label, 12)
    f.text(
        35,
        552,
        "* Meets predeclared descriptive screen; ? insufficient evidence. No cell implies field safety.",
        12,
    )
    f.save("statistical_applicability.svg")


def sensitivity():
    d = read("sensitivity_summary.json")["summary"]
    f = Figure(
        1000,
        550,
        "Finite population sensitivity",
        "Predeclared paired subset: 90 in-domain observations per law; grid budgets 3,5,9. Counts and mean model evaluations. No tuned selection.",
    )
    f.text(25, 35, "Bayesian population-resolution sensitivity", 23, "bold")
    f.text(
        25,
        58,
        "90 in-domain episodes per error law · fixed paired subset · no grid selected from performance",
        13,
    )
    for panel, fam in enumerate(("bounded", "gaussian")):
        x = 70 + panel * 475
        f.text(x + 198, 94, fam.title() + " error law", 17, "bold", "middle")
        for j, k in enumerate((3, 5, 9)):
            r = d[f"budget/{fam}/{k}/in_domain"]
            y = 126 + 115 * j
            f.text(x, y, f"{k} points per parameter", 13, "bold")
            last = x
            for tag, color in (
                ("correct", "#3d3d3d"),
                ("wrong", "#a34b34"),
                ("abstain", "#d9d9d9"),
                ("reject", "#8f8f8f"),
            ):
                w = 400 * r[tag] / 90
                if w:
                    f.rect(last, y + 11, w, 28, color, color)
                last += w
            f.text(
                x,
                y + 59,
                " / ".join(
                    str(r[t]) for t in ("correct", "wrong", "abstain", "reject")
                ),
                12,
            )
            f.text(
                x, y + 77, f"{r['mean_evaluations']:,.0f} mean model evaluations", 11
            )
    f.text(
        30,
        515,
        "Order of counts: correct / wrong / abstain / reject. Finer grids improve representation but are not exact continuous inference.",
        12,
    )
    f.save("population_budget.svg")


def paired():
    d = read("paired.json.gz")
    f = Figure(
        1040,
        620,
        "Paired comparison differences",
        "CID minus reference correct-issue and wrong-issue fractions; 400 stratified paired bootstrap draws. Descriptive intervals, not population confidence or superiority claims.",
    )
    f.text(25, 34, "Paired decision tradeoffs — full acquisition", 22, "bold")
    f.text(
        25,
        57,
        "CID minus reference · 180 episodes per law · 400 stratified bootstrap draws",
        13,
    )
    methods = ("RM_continuous", "BMU", "EDMF_joint", "CID_outer_box")
    x0 = 310
    x1 = 990
    lo = -0.4
    hi = 0.65

    def xp(v):
        return x0 + (v - lo) / (hi - lo) * (x1 - x0)

    for tick in (-0.4, -0.2, 0, 0.2, 0.4, 0.6):
        x = xp(tick)
        f.line(x, 88, x, 542, "#b9b9b9" if tick else "#222222")
        f.text(x, 567, f"{tick:+.1f}", 12, anchor="middle")
    y = 104
    for family in ("bounded", "gaussian"):
        for method in methods:
            rows = [
                r
                for r in d
                if r["cell"] == f"all/all/{family}/full/matched/in_domain"
                and r["alt"] == "CID"
                and r["ref"] == method
                and r["metric"] in ("correct", "wrong")
            ]
            if not rows:
                continue
            f.text(25, y + 5, f"{family.title()} · {method}", 12)
            for k, r in enumerate(sorted(rows, key=lambda r: r["metric"])):
                Y = y + 16 * k
                a, b = r["interval95"]
                v = r["difference"]
                color = "#303030" if r["metric"] == "correct" else "#a34b34"
                f.line(xp(a), Y, xp(b), Y, color)
                f.line(xp(a), Y - 3, xp(a), Y + 3, color)
                f.line(xp(b), Y - 3, xp(b), Y + 3, color)
                f.rect(xp(v) - 3, Y - 3, 6, 6, color, color)
            y += 61
    f.text(
        30,
        599,
        "Dark = correct-issue difference; rust = wrong-issue difference. Zero-width intervals reflect the resampled observations only.",
        12,
    )
    f.save("paired_tradeoffs.svg")


if __name__ == "__main__":
    structural()
    statistical()
    sensitivity()
    paired()
    from xml.etree import ElementTree as ET

    for p in sorted(OUT.glob("*.svg")):
        root = ET.parse(p).getroot()
        assert root.tag.endswith("svg")
        print(p.name, p.stat().st_size)
