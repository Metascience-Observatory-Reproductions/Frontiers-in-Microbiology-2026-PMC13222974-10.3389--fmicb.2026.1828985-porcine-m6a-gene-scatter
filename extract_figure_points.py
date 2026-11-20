"""Read the plotted dots of Figure 6A out of the article PDF and convert them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.3389--fmicb.2026.1828985.pdf (open access, not redistributed with this repository).
Writes two CSV files that the other scripts read:

  axes.csv     the five x and five y tick marks of Figure 6A (PDF coordinate, tick label)
  <name>.csv   one row per plotted dot: legend category, dot number within the category, drawing
               order, PDF x and y (pt), and the values read off the axes (mRNA log2FC on x,
               meRIP log2FC on y)

How it works. Figure 6A (page 10) is a vector graphic. Its text, including the axis labels and
the legend, is drawn as outlines, so the tick labels cannot be read from the PDF: the labels -6,
-3, 0, 3, 6 (x) and 6, 3, 0, -3, -6 (y) are taken from the printed figure, and the five tick
marks of each axis are found as short strokes next to the panel border. Each axis is calibrated
by least squares (value = a + b * pt); the largest tick residual is printed.
  - "background" dots: tiny filled circles (about 0.68 pt wide) whose fill colour is one of the nine
    legend swatches of "Background Genes" (the swatches are the filled circles right of the panel).
    A dot partly covered by a neighbour is cut into a polygon with more than four path segments
    (column path_items); its box centre is then off by up to 0.05 pt. When two dots of one colour
    overlap, the PDF also draws the shared part as a further polygon right after the first dot;
    that piece is not a dot and is skipped.
  - "key" dots: the large coloured circles (about 2.9 pt) of "Key Genes (16)", one per labelled gene.
Dots are kept in the order in which the PDF draws them.

Run:  python extract_figure_points.py
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3389--fmicb.2026.1828985.pdf"
OUT = HERE / "Frontiers-in-Microbiology-2026-PMC13222974-10.3389--fmicb.2026.1828985-porcine-m6a-gene-scatter.csv"
AXES = HERE / "axes.csv"
PAGE = 10

X_LABELS = [-6, -3, 0, 3, 6]          # left to right, read from the printed figure
Y_LABELS = [6, 3, 0, -3, -6]          # top to bottom
# legend order of "Background Genes" (top to bottom) and of "Key Genes (16)"
BACKGROUND = ["meRIP_UP_mRNA_UP", "meRIP_NS_mRNA_UP", "meRIP_Down_mRNA_UP",
              "meRIP_UP_mRNA_NS", "meRIP_NS_mRNA_NS", "meRIP_Down_mRNA_NS",
              "meRIP_UP_mRNA_Down", "meRIP_NS_mRNA_Down", "meRIP_Down_mRNA_Down"]
KEY = ["meRIP_UP_mRNA_UP", "meRIP_Down_mRNA_UP", "meRIP_UP_mRNA_Down", "meRIP_Down_mRNA_Down"]


def rgb(c):
    return tuple(round(float(v), 3) for v in c)


def same(c1, c2):
    return all(abs(a - b) < 0.006 for a, b in zip(c1, c2))


def find_panel_and_ticks(drawings):
    """The panel border (largest black stroked rectangle) and the tick marks next to it."""
    border = max((d for d in drawings if d["type"] == "s" and len(d["items"]) == 1 and d["items"][0][0] == "re"
                  and rgb(d["color"]) == (0.0, 0.0, 0.0)), key=lambda d: d["rect"].get_area())
    p = border["rect"]
    xt, yt = [], []
    for d in drawings:
        if d["type"] != "s" or any(it[0] != "l" for it in d["items"]):
            continue
        for it in d["items"]:
            a, b = it[1], it[2]
            if abs(a.y - b.y) < 1e-6 and abs(a.x - b.x) < 1.5 and p.x0 - 1.5 < min(a.x, b.x) and max(a.x, b.x) <= p.x0 + 0.01:
                yt.append(a.y)
            if abs(a.x - b.x) < 1e-6 and abs(a.y - b.y) < 1.5 and abs(min(a.y, b.y) - p.y1) < 0.01:
                xt.append(a.x)
    return p, sorted(xt), sorted(yt)


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    drawings = []
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group"):
            continue
        drawings.append(d)
    for k, d in enumerate(drawings, 1):
        d["order"] = k
    panel, xt, yt = find_panel_and_ticks(drawings)
    assert len(xt) == 5 and len(yt) == 5, (xt, yt)
    bx, ax_ = np.polyfit(xt, X_LABELS, 1)       # value = ax_ + bx * pt
    by, ay = np.polyfit(yt, Y_LABELS, 1)
    print(f"x: value = {ax_:.5f} + {bx:.6f} * pt, largest tick residual "
          f"{np.abs(ax_ + bx * np.array(xt) - X_LABELS).max():.5f}")
    print(f"y: value = {ay:.5f} + {by:.6f} * pt, largest tick residual "
          f"{np.abs(ay + by * np.array(yt) - Y_LABELS).max():.5f}")
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["axis", "tick_pt", "tick_label"])
        w.writerows([["x", f"{v:.3f}", t] for v, t in zip(xt, X_LABELS)] +
                    [["y", f"{v:.3f}", t] for v, t in zip(yt, Y_LABELS)])

    # legend swatches: filled circles to the right of the panel
    bg_sw = sorted([d for d in drawings if d["type"] == "f" and 1.5 < d["rect"].width < 1.9
                    and panel.x1 < d["rect"].x0 < panel.x1 + 15 and panel.y0 < d["rect"].y0 < panel.y1 and abs(d["rect"].width - d["rect"].height) < 0.05],
                   key=lambda d: d["rect"].y0)
    key_sw = sorted([d for d in drawings if d["type"] == "fs" and 2.4 < d["rect"].width < 2.8
                     and panel.x1 < d["rect"].x0 < panel.x1 + 15 and panel.y0 < d["rect"].y0 < panel.y1 and abs(d["rect"].width - d["rect"].height) < 0.05],
                    key=lambda d: d["rect"].y0)
    assert len(bg_sw) == 9 and len(key_sw) == 4, (len(bg_sw), len(key_sw))
    bg_col = [rgb(d["fill"]) for d in bg_sw]
    key_col = [rgb(d["fill"]) for d in key_sw]

    rows = []
    counts = {}
    pieces = 0
    for d in drawings:
        r = d["rect"]
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        if d["type"] != "f" or not (panel.x0 < cx < panel.x1 and panel.y0 < cy < panel.y1):
            continue
        if abs(r.width - r.height) > 0.12 and len(d["items"]) <= 4:
            continue
        col = rgb(d["fill"])
        if 0.5 <= r.width <= 0.75:
            hit = [k for k, c in enumerate(bg_col) if same(col, c)]
            kind, names, idx = "background", BACKGROUND, hit
        elif 2.7 <= r.width <= 3.1:
            hit = [k for k, c in enumerate(key_col) if same(col, c)]
            kind, names, idx = "key", KEY, hit
        else:
            continue
        if not idx:
            continue
        cat = names[idx[0]]
        # two overlapping dots of one colour leave a second, polygonal piece (the part they share)
        # drawn right after the first: not a dot of its own
        if (kind == "background" and rows and rows[-1]["kind"] == "background" and len(d["items"]) > 4
                and int(rows[-1]["draw_order"]) + 1 == d["order"] and rows[-1]["category"] == cat
                and abs(float(rows[-1]["x_pt"]) - cx) < 0.5 and abs(float(rows[-1]["y_pt"]) - cy) < 0.5):
            pieces += 1
            continue
        counts[(kind, cat)] = counts.get((kind, cat), 0) + 1
        rows.append({"kind": kind, "category": cat, "dot": counts[(kind, cat)], "draw_order": d["order"],
                     "path_items": len(d["items"]), "x_pt": f"{cx:.4f}", "y_pt": f"{cy:.4f}",
                     "mRNA_log2FC": f"{ax_ + bx * cx:.5f}", "meRIP_log2FC": f"{ay + by * cy:.5f}"})
    rows.sort(key=lambda r: (r["kind"] != "background", int(r["draw_order"])))
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for (kind, cat), n in counts.items():
        print(f"{kind:10s} {cat:22s} {n} dots")
    print(f"{pieces} polygonal piece(s) shared by two overlapping dots of one colour not counted as dots")
    print(f"wrote {OUT.name}: {len(rows)} dots; wrote {AXES.name}")


if __name__ == "__main__":
    main()
