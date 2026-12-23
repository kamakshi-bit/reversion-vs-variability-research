# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib==3.10.*", "pandas==2.*", "pillow", "python-pptx==1.*"]
# ///
"""Draw the four manuscript figures in Diabetologia format from the frozen results.

Run the analysis pipeline first (Rscript run_all.R), then, from anywhere:
    uv run figures/make_figures.py
Writes figures/final/ and figures/figure_values_check.csv. Nothing is estimated here:
every plotted number is read from a results file, or is a subtraction of two counts.
"""
import io
import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Cm, Pt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "final"
T, C = "outputs/tables/", "outputs/charls/tables/"
FILES = {  # results file -> pipeline step that makes it
    T + "F1_flow_data.csv": "analysis/10_figures.R",
    "outputs/data/kdpp_long.rds": "analysis/01_load_stage.R",
    T + "attrition.csv": "analysis/02_observed.R",
    T + "primary_outcomes.csv": "analysis/05_excess.R",
    T + "tipping_point.csv": "analysis/08_tipping_point.R",
    T + "tipping_point_comparators.csv": "analysis/08_tipping_point.R",
    T + "paper/Table2_primary_outcomes.csv": "analysis/11_tables.R",
    C + "id_link.csv": "analysis/20_charls_load.R",
    C + "attrition.csv": "analysis/20_charls_load.R",
    "outputs/charls/data/charls.rds": "analysis/20_charls_load.R",
    C + "fpg_transitions_observed.csv": "analysis/22_charls_observed.R",
    C + "excess_all_cells.csv": "analysis/23_charls_nulls.R",
    C + "primary_outcomes.csv": "analysis/23_charls_nulls.R",
    C + "variance_decomposition_with_kdpp.csv": "analysis/25_charls_variance.R",
    "outputs/manuscript_numbers.md": "analysis/98_manuscript_numbers.R",
}
FROZEN = "7c7db6f"  # commit of the manuscript_numbers.md the manuscript was written from

W = 17.4  # cm, full journal width
FS = 8    # pt, all text
LW = 0.75
COL = {"obs": "#4C5988", "A": "#C04140", "C": "#9270A5", "CLT": "#B4B4B4", "CLT_line": "#9A9999",
       "blue": "#CADAE8", "cream": "#F7F0E2", "grey": "#E2E0D9"}
TEST = {"hba1c": "HbA1c", "fpg": "FPG", "ohpg": "2hPG"}
KIND = {"normal": "reversion", "diabetes": "progression"}
BANNED = r"wobble|noise|real change|fake|lasting change|\bpersons?\b"

rows = []    # figure_values_check.csv
texts = {}   # figure -> every string drawn


def read(path):
    return pd.read_csv(ROOT / path)


def one(df, **kw):
    for k, v in kw.items():
        df = df[df[k] == v]
    assert len(df) == 1, (kw, len(df))
    return df.iloc[0]


def num(n):
    """Journal style: thousands comma only from 10,000."""
    return f"{n:,}" if n >= 10000 else str(n)


def record(fig, panel, label, value, src, where, digits=1, md="", md_frozen="", table="", table_src="", plotted=True):
    """One row of the check file. md / md_frozen / table are the reported strings, '' if not reported."""
    shown = f"{value:.{digits}f}"
    bad = []
    for name, rep in (("manuscript_numbers.md", md), (f"manuscript_numbers.md at {FROZEN}", md_frozen), (table_src, table)):
        if rep != "" and abs(float(rep) - float(shown)) > 1e-9:
            bad.append(f"{name} has {rep}")
    rows.append({"figure": fig, "panel": panel, "label": label, "plotted": plotted, "value": value, "value_rounded": shown,
                 "source_file": src, "source_column_row": where, "manuscript_numbers": md, f"manuscript_numbers_{FROZEN}": md_frozen,
                 "table_value": table, "table_source": table_src, "mismatch": "; ".join(bad)})


# ---------------------------------------------------------------- output
def mm_text_check(name, fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W_px, H_px = fig.canvas.get_width_height()
    found = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    for t in found:
        b = t.get_window_extent(r)
        assert t.get_fontsize() >= FS, (name, t.get_text())
        assert b.x0 >= 0 and b.y0 >= 0 and b.x1 <= W_px and b.y1 <= H_px, f"{name}: clipped text {t.get_text()!r}"
    texts.setdefault(name, []).extend(t.get_text() for t in found)


def save(fig, name):
    mm_text_check(name, fig)
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.eps")
    for dpi, target in ((600, f"{name}.tif"), (300, f"{name}_preview.png")):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi)
        im = Image.open(buf).convert("RGB")
        im.save(OUT / target, dpi=(dpi, dpi), **({"compression": None} if target.endswith("tif") else {}))
    plt.close(fig)


class Diagram:
    """Boxes and straight arrows in cm (origin top left), drawn by matplotlib and as editable pptx."""

    def __init__(self, name, h):
        self.name, self.h, self.boxes, self.arrows = name, h, [], []

    def box(self, x, y, w, h, text, fill):
        self.boxes.append((x, y, w, h, text, COL[fill]))

    def arrow(self, x1, y1, x2, y2):
        self.arrows.append((x1, y1, x2, y2))

    def draw(self):
        fig = plt.figure(figsize=(W / 2.54, self.h / 2.54))
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set(xlim=(0, W), ylim=(self.h, 0))
        ax.axis("off")
        for x1, y1, x2, y2 in self.arrows:
            ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.36", color="black",
                                                                lw=LW, shrinkA=0, shrinkB=0))
        labels = []
        for x, y, w, h, text, fill in self.boxes:
            ax.add_patch(Rectangle((x, y), w, h, fc=fill, ec="black", lw=LW))
            labels.append(ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=FS, linespacing=1.15))
        fig.canvas.draw()
        for (x, y, w, h, text, _), t in zip(self.boxes, labels):
            b = t.get_window_extent().transformed(ax.transData.inverted())
            assert b.width < w - 0.1 and abs(b.height) < h - 0.1, f"{self.name}: text does not fit its box: {text!r}"
        save(fig, self.name)
        self.pptx()

    def pptx(self):
        prs = Presentation()
        # exact figure size (Cm() truncates), and not the template's "screen4x3" type
        prs.slide_width, prs.slide_height = round(W * 360000), round(self.h * 360000)
        del prs.element.sldSz.attrib["type"]
        sl = prs.slides.add_slide(prs.slide_layouts[6])
        shapes = []
        for x, y, w, h, text, fill in self.boxes:
            s = sl.shapes.add_shape(MSO_SHAPE.RECTANGLE, Cm(x), Cm(y), Cm(w), Cm(h))
            s.shadow.inherit = False
            s.fill.solid()
            s.fill.fore_color.rgb = RGBColor.from_string(fill[1:])
            s.line.color.rgb, s.line.width = RGBColor(0, 0, 0), Pt(LW)
            tf = s.text_frame
            tf.word_wrap, tf.vertical_anchor = False, MSO_ANCHOR.MIDDLE
            tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Cm(0.05)
            for i, line in enumerate(text.split("\n")):
                p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
                p.alignment = PP_ALIGN.CENTER
                run = p.add_run()
                run.text = line
                run.font.size, run.font.name, run.font.bold = Pt(FS), FONT, False
                run.font.color.rgb = RGBColor(0, 0, 0)
            shapes.append(s)

        def site(px, py):  # connection site (0 top, 1 left, 2 bottom, 3 right) at this point, if any
            for s, (x, y, w, h, *_) in zip(shapes, self.boxes):
                for k, (sx, sy) in enumerate(((x + w / 2, y), (x, y + h / 2), (x + w / 2, y + h), (x + w, y + h / 2))):
                    if abs(sx - px) < 0.01 and abs(sy - py) < 0.01:
                        return s, k

        for x1, y1, x2, y2 in self.arrows:
            c = sl.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Cm(x1), Cm(y1), Cm(x2), Cm(y2))
            if site(x1, y1):
                c.begin_connect(*site(x1, y1))
            if site(x2, y2):
                c.end_connect(*site(x2, y2))
            c.line.color.rgb, c.line.width = RGBColor(0, 0, 0), Pt(LW)
            ln = c.line._get_or_add_ln()
            ln.append(ln.makeelement(qn("a:tailEnd"), {"type": "triangle"}))
        for s in sl.shapes:
            s._element.find(".//" + qn("a:effectRef")).set("idx", "0")  # no theme shadow
            assert s.left >= 0 and s.top >= 0 and s.left + s.width <= prs.slide_width and s.top + s.height <= prs.slide_height, s.name
        prs.save(OUT / f"{self.name}.pptx")


def axes(fig, h, x, y, w, ht):
    """Axes placed in cm from the top left."""
    ax = fig.add_axes([x / W, 1 - (y + ht) / h, w / W, ht / h])
    ax.spines[["top", "right"]].set_visible(False)
    return ax


def panel_label(fig, h, x, y, s):
    fig.text(x / W, 1 - y / h, s, fontsize=FS + 2, ha="left", va="top")


# ---------------------------------------------------------------- manuscript_numbers.md
def parse_md(text):
    """{key: reported string} for every value the figures use."""
    v, cell, sec = {}, None, ""
    for line in text.splitlines():
        if line.startswith("## "):
            sec, cell = line, None
        if line.startswith("### "):
            t, kind, iv = line[4:].split()
            cell = (t, kind, iv)
        m = re.match(r"Observed: (\d+)/(\d+) = ([\d.]+)%", line)
        if m and cell:
            v[(*cell, "obs")], v[(*cell, "n")] = m[3], m[2]
        c = [x.strip() for x in line.strip("|").split("|")]
        nums = lambda s: re.findall(r"-?\d+\.\d+", s)
        if cell and c[0] in ("A", "B", "C") and len(c) > 5:
            v[(*cell, c[0], "exp")] = c[1]
            for k, x in zip(("excess", "lo", "hi"), nums(c[2])):
                v[(*cell, c[0], k)] = x
        if sec.startswith("## 1.") and c[0] == "n":
            v["intervention"], v["control"], v["enrolled"] = c[1:4]
        if sec.startswith("## 6.") and len(c) == 6 and nums(c[1]):
            v[(*c[0].split(), "tip")], v[(*c[0].split(), "pub")] = c[1], c[2]
        if sec.startswith("## 7.") and len(c) == 6 and c[2] in ("C", "C_LT"):
            for k, x in zip(("share", "lo", "hi"), nums(c[4])):
                v[(c[0], c[1], c[2], k)] = x
        if sec.startswith("## 10.") and len(c) == 8 and c[1] in KIND.values() and "/" in c[2]:
            v[("CHARLS", c[1], "n")], v[("CHARLS", c[1], "obs")] = re.match(r"\d+/(\d+) = ([\d.]+)%", c[2]).groups()
            v[("CHARLS", c[1], c[0], "exp")] = c[3]
            for k, x in zip(("excess", "lo", "hi"), nums(c[4])):
                v[("CHARLS", c[1], c[0], k)] = x
    return v


# ---------------------------------------------------------------- figures
def fig1():
    d = Diagram("Fig1", 9.5)
    xs, w = (0.1, 9.3), 8.0
    d.box(0.1, 0.1, W - 0.2, 0.9, "Within-individual change in a glycaemic test result", "grey")
    cols = (("Measurement variability\nAnalytical imprecision and\nshort-term biological variation",
             "Null C: published analytical and\nbiological CV (K-DPP and CHARLS)\nNull C-LT: long-term analytical CV",
             "Observed transitions > Null C",
             "Change beyond\nmeasurement variability"),
            ("Transient fluctuation\nYear-to-year variation around\na stable individual mean",
             "Nulls A and B: estimated from\nrepeated measurements (K-DPP only)",
             "Observed transitions > Nulls A and B",
             "Sustained change\nPersistent within-individual shift beyond\nmeasurement variability and transient fluctuation"))
    for x, col in zip(xs, cols):
        bottom = 1.0
        for text, y, h, fill in zip(col, (1.8, 4.0, 6.2, 7.9), (1.4, 1.4, 0.9, 1.5), ("blue", "cream", "grey", "blue")):
            d.arrow(x + w / 2, bottom, x + w / 2, y)
            d.box(x, y, w, h, text, fill)
            bottom = y + h
    d.draw()


def fig2(md, old):
    src = T + "F1_flow_data.csv"
    lab = read(src)["label"]

    def grab(pattern):
        hit = [m for m in (re.search(pattern, s) for s in lab) if m]
        assert len(hit) == 1, pattern
        return [int(re.sub(",", "", g)) if "." not in g else float(g) for g in hit[0].groups()]

    (scr,), (idrs, pct) = grab(r"Screened with IDRS\nn = ([\d,]+)"), grab(r"IDRS >= 60\nn = ([\d,]+) \(([\d.]+)%\)")
    ogtt, dm = grab(r"OGTT\nn = ([\d,]+); excluded with diabetes n = (\d+)")
    enr, cl = grab(r"Enrolled n = ([\d,]+) in (\d+) clusters")
    (ctl,), (itv,) = grab(r"^Control\nn = (\d+)"), grab(r"^Intervention\nn = (\d+)")
    assert ogtt - dm == enr == ctl + itv

    def rec(label, v, s, where, key=None, digits=0):
        record("Fig2", "", label, v, s, where, digits, md.get(key, ""), old.get(key, ""))

    for l, v, k in (("Screened with IDRS", scr, None), ("IDRS ≥60", idrs, None), ("Attended OGTT", ogtt, None), ("Diabetes on OGTT", dm, None),
                    ("Enrolled", enr, "enrolled"), ("Clusters", cl, None), ("Intervention", itv, "intervention"), ("Control", ctl, "control")):
        rec(l, v, src, "label", k)
    rec("IDRS ≥60 (%)", pct, src, "label", digits=1)
    rec("IDRS <60", scr - idrs, src, "label: screened minus IDRS ≥60")
    rec("Did not attend OGTT", idrs - ogtt, src, "label: IDRS ≥60 minus OGTT")

    a = read(T + "attrition.csv").query("arm == 'overall'")
    seen = {}
    for t in TEST:
        x = a[a.test == t]
        base = x[x.visit == 12].n.sum()
        # 24-month n excludes those whose 2hPG was missing by design (already outside column n)
        seen[t] = [base] + [(x[x.visit == v].n - x[x.visit == v].n_missing).sum() for v in (12, 24)]
        for v, n in zip((0, 12, 24), seen[t]):
            rec(f"{TEST[t]} available, {v} months", int(n), T + "attrition.csv",
                f"arm=overall, test={t}: " + ("sum of n at visit 12" if v == 0 else f"sum of n - n_missing at visit {v}"))

    link, att = read(C + "id_link.csv").iloc[0], read(C + "attrition.csv")
    b11, both = int(link.n_blood11), int(link.n_blood11_and_15)
    valid = int(one(att, test="fpg", step="7 valid test 2015").n)
    tr = read(C + "fpg_transitions_observed.csv").drop_duplicates("from").set_index("from").row_n
    assert tr.sum() == valid
    # Two counts from the individual-level file; only the aggregates leave R.
    r = subprocess.run(["Rscript", "-e", """suppressMessages(library(data.table))
        b <- readRDS("outputs/charls/data/charls.rds")$d[blood11 & blood15]
        m <- yaml::read_yaml("config/analysis.yaml")$charls
        ok <- function(g, f) f %in% 1 & !is.na(g) & g >= m$fpg_min
        old <- !is.na(b$age) & b$age >= m$min_age
        v <- ok(b$glu11, b$fast11_code) & ok(b$glu15, b$fast15_code)
        cat("\\nCOUNTS", sum(!old), sum(old & !v), "\\n")"""], cwd=ROOT, capture_output=True, text=True, check=True)
    young, nofpg = map(int, re.search(r"COUNTS (\d+) (\d+)", r.stdout).groups())
    assert young + nofpg == both - valid
    rds = "outputs/charls/data/charls.rds"
    fo = C + "fpg_transitions_observed.csv"
    rec("2011 blood sample", b11, C + "id_link.csv", "n_blood11")
    rec("Blood samples in 2011 and 2015", both, C + "id_link.csv", "n_blood11_and_15")
    rec("No 2015 blood sample", b11 - both, C + "id_link.csv", "n_blood11 - n_blood11_and_15")
    rec("Excluded before FPG sample", both - valid, C + "id_link.csv; " + C + "attrition.csv", "n_blood11_and_15 - n (fpg, step 7)")
    rec("Aged <45 years or age not recorded", young, rds, "count among those with both blood samples")
    rec("No valid FPG at one or both waves", nofpg, rds, "count among those with both blood samples, aged ≥45")
    rec("Aged ≥45 with valid FPG at both waves", valid, C + "attrition.csv", "n (fpg, step 7 valid test 2015)")
    rec("Normoglycaemia in 2011", int(tr["normal"]), fo, "row_n, from=normal")
    rec("Diabetes in 2011", int(tr["diabetes"]), fo, "row_n, from=diabetes")
    rec("Prediabetes in 2011", int(tr["prediabetes"]), fo, "row_n, from=prediabetes", ("CHARLS", "reversion", "n"))

    d = Diagram("Fig2", 12.6)
    x, w, sx, sw, h, m = 0.1, 4.9, 5.4, 3.0, 1.0, 2.55
    main = [f"K-DPP: screened\nwith IDRS, n = {num(scr)}", f"IDRS ≥60, n = {num(idrs)} ({pct:.1f}%)", f"Attended OGTT, n = {num(ogtt)}",
            f"Enrolled and randomised\n({cl} clusters), n = {num(enr)}"]
    side = [f"IDRS <60, n = {num(scr - idrs)}", f"Did not attend\nOGTT, n = {num(idrs - ogtt)}", f"Excluded: diabetes\non OGTT, n = {num(dm)}"]
    for i, t in enumerate(main):
        y = 0.1 + 2.1 * i
        d.box(x, y, w, h, t, "blue")
        if i < 3:
            d.arrow(m, y + h, m, y + 2.1)
            d.arrow(m, y + 1.55, sx, y + 1.55)
            d.box(sx, y + 1.1, sw, 0.9, side[i], "grey")
    for bx, name, n in ((0.1, "Intervention", itv), (3.2, "Control", ctl)):
        d.arrow(bx + 1.5, 7.4, bx + 1.5, 8.4)
        d.box(bx, 8.4, 3.0, h, f"{name}, n = {num(n)}", "cream")
        d.arrow(bx + 1.5, 9.4, bx + 1.5, 10.4)
    lines = [f"{v} months: " + ", ".join(f"{TEST[t]} {num(int(seen[t][i]))}" for t in TEST) for i, v in enumerate((0, 12, 24))]
    d.box(x, 10.4, 8.3, 2.1, "Analysed (n with each test)\n" + "\n".join(lines), "blue")

    x, w, sx, sw, m = 8.9, 4.6, 12.4, 4.9, 11.2
    main = [f"CHARLS: blood sample\nin 2011, n = {num(b11)}", f"Blood samples in 2011\nand 2015, n = {num(both)}",
            f"Aged ≥45 years with valid FPG\nat both waves, n = {num(valid)}", f"FPG-defined prediabetes\nin 2011, at risk of\ntransition, n = {num(int(tr['prediabetes']))}"]
    side = [f"No 2015 blood sample, n = {num(b11 - both)}",
            f"Excluded, n = {num(both - valid)}\nAged <45 years or age\nnot recorded, n = {num(young)}\nNo valid FPG at one or\nboth waves, n = {num(nofpg)}",
            f"Not at risk in 2011\nNormoglycaemia, n = {num(int(tr['normal']))}\nDiabetes by FPG or history, n = {num(int(tr['diabetes']))}"]
    ys, hs = (0.1, 3.7, 7.3, 10.9), (1.0, 1.0, 1.0, 1.6)
    for i, t in enumerate(main):
        d.box(x, ys[i], w, hs[i], t, "blue")
        if i < 3:
            d.arrow(m, ys[i] + hs[i], m, ys[i + 1])
            c, sh = (ys[i] + hs[i] + ys[i + 1]) / 2, (0.9, 2.1, 1.4)[i]
            d.arrow(m, c, sx, c)
            d.box(sx, c - sh / 2, sw, sh, side[i], "grey")
    d.draw()


def fig3(md, old):
    h = 17.0
    fig = plt.figure(figsize=(W / 2.54, h / 2.54))
    style = {"obs": dict(marker="o", color=COL["obs"], label="Observed"), "A": dict(marker="s", color=COL["A"], label="Null A"),
             "C": dict(marker="^", color=COL["C"], label="Null C"),
             "C_LT": dict(marker="D", color=COL["CLT"], markeredgecolor=COL["CLT_line"], ecolor=COL["CLT_line"], label="Null C-LT")}
    k_src, c_src, c_po = T + "primary_outcomes.csv", C + "excess_all_cells.csv", C + "primary_outcomes.csv"
    k, t2, c, cp = read(k_src), read(T + "paper/Table2_primary_outcomes.csv"), read(c_src), read(c_po)

    def draw(ax, i, key, v, lo=None, hi=None, dx=0.0):
        s = dict(style[key])
        ec = s.pop("ecolor", s["color"])
        if lo is not None:
            ax.plot([i + dx] * 2, [lo, hi], color=ec, lw=LW, solid_capstyle="butt", zorder=2)
        ax.plot(i + dx, v, ls="none", ms=4.2 if key != "C_LT" else 3.6, zorder=3, **s)

    def expected(panel, label, name, r, src, where, key, tab, tab_src, digits, drawn=True):
        for col, kk in (("exp_pct", "exp"), ("exp_lo", "exp_lo"), ("exp_hi", "exp_hi")):
            record("Fig3", panel, f"{label}: {name} expected" + {"exp": "", "exp_lo": ", lower", "exp_hi": ", upper"}[kk], r[col], src,
                   f"{col}; {where}", digits, md.get((*key, kk), ""), old.get((*key, kk), ""), tab.get(kk, ""), tab_src if kk in tab else "", drawn)
        for col, kk in (("excess", "excess"), ("excess_lo", "lo"), ("excess_hi", "hi")):
            record("Fig3", panel, f"{label}: excess over {name}" + {"excess": "", "lo": ", lower", "hi": ", upper"}[kk], r[col], src,
                   f"{col}; {where}", digits, md[(*key, kk)], old.get((*key, kk), ""), tab[kk], tab_src, plotted=False)

    ax = axes(fig, h, 1.3, 0.5, 16.0, 6.0)
    ticks = []
    nums = lambda s: re.findall(r"[-+]?\d+\.\d+", s)
    cells = [(t, to, iv) for t in ("hba1c", "fpg") for to in KIND for iv in ("0->12", "12->24")]
    for i, (t, to, iv) in enumerate(cells):
        label = f"{TEST[t]} {KIND[to]}, {iv.replace('->', '–')} months"
        mk = (TEST[t], KIND[to], iv.replace("->", "→"))
        for key, dx in (("A", 0.0), ("B", None), ("C", 0.24)):  # Null B: checked against Table 2, not drawn
            null = {"A": "primary_A", "B": "primary_B", "C": "published_C"}[key]
            r = one(k, test=t, interval=iv, transition=f"prediabetes -> {to}", null=null)
            p = one(t2, Test=t.upper(), Interval=iv, Transition=f"prediabetes to {to}", Null=key)
            tab = dict(zip(("exp", "exp_lo", "exp_hi", "excess", "lo", "hi"), nums(p["Expected % [95%]"]) + nums(p["Excess [95%]"])))
            if key == "A":
                draw(ax, i, "obs", r.obs_pct, dx=-0.24)
                record("Fig3", "a", f"{label}: observed", r.obs_pct, k_src, f"obs_pct; {t}, {iv}, {to}", 2, md[(*mk, "obs")], old[(*mk, "obs")])
                record("Fig3", "a", f"{label}: observed, as in Table 2", r.obs_pct, k_src, f"obs_pct; {t}, {iv}, {to}", 1,
                       table=nums(p["Observed % (n/N)"])[0], table_src="Table2_primary_outcomes.csv", plotted=False)
                record("Fig3", "a", f"{label}: n at risk", r.obs_row_n, k_src, f"obs_row_n; {t}, {iv}, {to}", 0, md[(*mk, "n")], old[(*mk, "n")])
                ticks.append(f"{TEST[t]}\n{KIND[to]},\n{iv.replace('->', '–')} months\n(n = {num(int(r.obs_row_n))})")
            if dx is not None:
                draw(ax, i, key, r.exp_pct, r.exp_lo, r.exp_hi, dx)
            expected("a", label, f"Null {key}", r, k_src, f"{null}, {t}, {iv}, {to}", (*mk, key), tab, "Table2_primary_outcomes.csv", 1, dx is not None)
    ax.set(xlim=(-0.5, 7.5), ylim=(0, 50), xticks=range(8), xticklabels=ticks, xlabel="Transition", ylabel="Transitions (%)")

    bx = axes(fig, h, 1.3, 9.0, 7.4, 6.0)
    ticks = []
    for i, to in enumerate(KIND):
        label = f"FPG {KIND[to]}, 2011–2015"
        for key, dx in (("C", 0.0), ("C_LT", 0.24)):
            r = one(c, null=f"charls_{key}", **{"from": "prediabetes", "to": to})
            p = one(cp, null=f"charls_{key}", transition=f"prediabetes -> {to}")
            tab = {a: f"{p[b]:.2f}" for a, b in (("exp", "exp_pct"), ("excess", "excess"), ("lo", "excess_lo"), ("hi", "excess_hi"))}
            mk = ("CHARLS", KIND[to])
            if key == "C":
                draw(bx, i, "obs", r.obs_pct, dx=-0.24)
                record("Fig3", "b", f"{label}: observed", r.obs_pct, c_src, f"obs_pct; {to}", 2, md[(*mk, "obs")], old[(*mk, "obs")],
                       f"{p.obs_pct:.2f}", "charls/tables/primary_outcomes.csv")
                record("Fig3", "b", f"{label}: n at risk", r.obs_row_n, c_src, f"obs_row_n; {to}", 0, md[(*mk, "n")], old[(*mk, "n")],
                       str(p.at_risk), "charls/tables/primary_outcomes.csv")
                ticks.append(f"FPG\n{KIND[to]},\n2011–2015\n(n = {num(int(r.obs_row_n))})")
            draw(bx, i, key, r.exp_pct, r.exp_lo, r.exp_hi, dx)
            expected("b", label, f"Null {key.replace('_', '-')}", r, c_src, f"charls_{key}, {to}", (*mk, key), tab, "charls/tables/primary_outcomes.csv", 2)
    # axis starts below 0 so that markers near 0% are not cut
    bx.set(xlim=(-0.5, 1.5), ylim=(-3, 70), yticks=range(0, 71, 10), xticks=range(2), xticklabels=ticks, xlabel="Transition", ylabel="Transitions (%)")
    hs = [Line2D([], [], ls="none", ms=4.2, **{a: b for a, b in s.items() if a != "ecolor"}) for s in style.values()]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(9.6 / W, 1 - 9.0 / h), frameon=False, borderaxespad=0)
    panel_label(fig, h, 0.1, 0.05, "a")
    panel_label(fig, h, 0.1, 8.5, "b")
    save(fig, "Fig3")


def fig4(md, old):
    h = 9.2
    fig = plt.figure(figsize=(W / 2.54, h / 2.54))
    v_src = C + "variance_decomposition_with_kdpp.csv"
    v = read(v_src)
    ax = axes(fig, h, 2.1, 0.6, 5.5, 5.4)
    # Participants behind each variance estimate: same filter as within_person_variance() in
    # R/null_models.R (values not on medication, participants with every visit). Counts only.
    r = subprocess.run(["Rscript", "-e", """suppressMessages(library(data.table))
        n <- function(d) { k <- d[on_med == FALSE & !is.na(value), .N, by = id]$N; c(sum(k == max(k)), max(k)) }
        k <- as.data.table(readRDS("outputs/data/kdpp_long.rds"))
        for (t in c("hba1c", "fpg", "ohpg")) cat("\\nCONTRIB", "K-DPP", t, n(k[test == t]))
        cat("\\nCONTRIB", "CHARLS", "fpg", n(readRDS("outputs/charls/data/charls.rds")$fpg), "\\n")"""],
                       cwd=ROOT, capture_output=True, text=True, check=True)
    for study, t, n, visits in re.findall(r"CONTRIB (\S+) (\S+) (\d+) (\d+)", r.stdout):
        src = "outputs/data/kdpp_long.rds" if study == "K-DPP" else "outputs/charls/data/charls.rds"
        assert int(visits) == {"K-DPP": 3, "CHARLS": 2}[study]
        print(f"Fig4a n, {study} {TEST[t]}: {n} (all {visits} visits)")
        record("Fig4", "a", f"{study} {TEST[t]}: n contributing to within-individual variance (for legend)", int(n), src,
               f"count of id with value and on_med = FALSE at all {visits} visits; {t}", 0, plotted=False)
    labels = []
    for i, (study, t, null, yrs) in enumerate((("K-DPP", "hba1c", "published_C", 2), ("K-DPP", "fpg", "published_C", 2),
                                               ("K-DPP", "ohpg", "published_C", 2), ("CHARLS", "fpg", "charls_C", 4))):
        r = one(v, study=study, test=t, wobble=null)
        assert r.span.startswith(f"{yrs} years")
        s, lo, hi = (100 * r[c] for c in ("share_published", "share_lo", "share_hi"))
        ax.barh(i, s, 0.55, color=COL["C"], ec="black", lw=LW)
        ax.barh(i, 100 - s, 0.55, left=s, color=COL["blue"], ec="black", lw=LW, clip_on=False)
        ax.errorbar(s, i, xerr=[[s - lo], [hi - s]], color="black", lw=LW, capsize=2.5, capthick=LW)
        name = f"{study} {TEST[t]}"
        labels.append(f"{study}\n{TEST[t]}\n({yrs} years)")
        for col, kk in (("share_published", "share"), ("share_lo", "lo"), ("share_hi", "hi")):
            key = (study, TEST[t], "C", kk)
            # reported as a proportion with 3 decimals; plotted as 100 x
            record("Fig4", "a", f"{name}: share explained, proportion ({kk}; plotted as %)", r[col], v_src, f"{col}; {study}, {t}, {null}", 3, md[key], old[key])
        record("Fig4", "a", f"{name}: remainder, %", 100 - s, v_src, f"100 * (1 - share_published); {study}, {t}, {null}", 1)
    ax.set(xlim=(0, 100), ylim=(3.6, -0.6), yticks=range(4), yticklabels=labels, xlabel="Within-individual variance (%)", ylabel="Study and test")
    fig.legend(handles=[Patch(fc=COL["C"], ec="black", lw=LW, label="Measurement variability (published, short-term)"),
                        Patch(fc=COL["blue"], ec="black", lw=LW, label="Transient fluctuation and sustained change")],
               loc="upper left", bbox_to_anchor=(0.6 / W, 1 - 7.3 / h), frameon=False, borderaxespad=0)

    t_src, l_src = T + "tipping_point.csv", T + "tipping_point_comparators.csv"
    tip = read(t_src)
    bx = axes(fig, h, 11.7, 0.6, 5.5, 5.4)
    labels = []
    order = [("hba1c", "normal", "0->12"), ("hba1c", "normal", "12->24"), ("hba1c", "diabetes", "0->12"), ("fpg", "normal", "0->12"), ("fpg", "normal", "12->24")]
    assert len(tip) == len(order)
    for i, (t, to, iv) in enumerate(order):
        r = one(tip, test=t, to=to, interval=iv)
        pub, tp = 100 * r.current_cv, 100 * r.tipping_cv
        bx.plot([pub, tp], [i, i], color="black", lw=LW, zorder=1)
        bx.plot(pub, i, "^", color=COL["C"], ms=5.5, zorder=3)
        bx.plot(tp, i, "o", color=COL["obs"], ms=5.5, zorder=3)
        mk = (TEST[t], KIND[to], iv.replace("->", "→"))
        label = f"{TEST[t]} {KIND[to]}, {iv.replace('->', '–')} months"
        labels.append(label.replace(", ", ",\n"))
        record("Fig4", "b", f"{label}: tipping-point CV, %", tp, t_src, f"100 * tipping_cv; {t}, {iv}, {to}", 2, md[(*mk, "tip")], old[(*mk, "tip")])
        record("Fig4", "b", f"{label}: published total CV, %", pub, t_src, f"100 * current_cv; {t}, {iv}, {to}", 2, md[(*mk, "pub")], old[(*mk, "pub")])
    comp = read(l_src)
    r = one(comp[comp.comparator.str.contains("QC level 1", na=False)], test="hba1c")
    n_a1c = sum(o[0] == "hba1c" for o in order)
    ref = dict(color=COL["CLT_line"], lw=1, ls=(0, (6, 3)))
    bx.plot([100 * r.cv] * 2, [-0.5, n_a1c - 0.5], zorder=2, **ref)
    tab3 = one(read(T + "paper/Table3_variance_tipping_Comparators.csv").query("Comparator.str.contains('QC level 1')", engine="python"), Test="HBA1C")
    record("Fig4", "b", "HbA1c: total CV with long-term analytical variation, %", 100 * r.cv, l_src, "100 * cv; hba1c, QC level 1", 2,
           table=str(tab3["CV %"]), table_src="Table3_variance_tipping_Comparators.csv")
    bx.set(xlim=(0, 8), ylim=(4.6, -0.6), yticks=range(5), yticklabels=labels, xlabel="Within-individual CV (%)", ylabel="Transition")
    fig.legend(handles=[Line2D([], [], ls="none", marker="o", color=COL["obs"], ms=5.5, label="Tipping-point CV"),
                        Line2D([], [], ls="none", marker="^", color=COL["C"], ms=5.5, label="Published total CV"),
                        Line2D([], [], label="Total CV with long-term analytical variation\n(HbA1c only)", **ref)],
               loc="upper left", bbox_to_anchor=(9.5 / W, 1 - 7.3 / h), frameon=False, borderaxespad=0, handlelength=2.6)
    panel_label(fig, h, 0.1, 0.05, "a")
    panel_label(fig, h, 8.8, 0.05, "b")
    save(fig, "Fig4")


# ---------------------------------------------------------------- run
FILES[T + "paper/Table3_variance_tipping_Comparators.csv"] = "analysis/11_tables.R"
missing = [f for f in FILES if not (ROOT / f).exists()]
if missing:
    sys.exit("Missing input files; run the pipeline first (Rscript run_all.R):\n" + "\n".join(f"  {f}  <- {FILES[f]}" for f in missing))

FONT = next(f for f in ("Arial", "Helvetica", "Liberation Sans") if any(e.name == f for e in font_manager.fontManager.ttflist))
plt.rcParams.update({"font.family": FONT, "font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FS, "ytick.labelsize": FS,
                     "legend.fontsize": FS, "axes.linewidth": LW, "xtick.major.width": LW, "ytick.major.width": LW, "axes.grid": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "axes.unicode_minus": False})

OUT.mkdir(parents=True, exist_ok=True)
md = parse_md((ROOT / "outputs/manuscript_numbers.md").read_text())
old = parse_md(subprocess.run(["git", "show", f"{FROZEN}:outputs/manuscript_numbers.md"], cwd=ROOT, capture_output=True, text=True, check=True).stdout)
fig1()
fig2(md, old)
fig3(md, old)
fig4(md, old)

chk = pd.DataFrame(rows)
chk.to_csv(ROOT / "figures" / "figure_values_check.csv", index=False)
bad = [(f, s) for f, ss in texts.items() for s in ss if re.search(BANNED, s, re.I)]
assert not bad, bad

print("Font:", FONT)
for n in range(1, 5):
    for ext in (".tif", "_preview.png"):
        im = Image.open(OUT / f"Fig{n}{ext}")
        dpi = round(float(im.info["dpi"][0]))
        print(f"Fig{n}{ext}: {im.width} x {im.height} px, {im.width / dpi * 2.54:.2f} x {im.height / dpi * 2.54:.2f} cm, {dpi} dpi, {im.mode}")
print(f"{chk.plotted.sum()} plotted values, {(~chk.plotted).sum()} cross-check only; rows with a mismatch: {(chk.mismatch != '').sum()}")
print(chk[chk.mismatch != ""][["figure", "label", "value", "mismatch"]].to_string(index=False))
