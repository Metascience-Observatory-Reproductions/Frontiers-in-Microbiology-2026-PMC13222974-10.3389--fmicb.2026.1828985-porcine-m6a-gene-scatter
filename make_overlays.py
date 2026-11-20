"""Overlay the generated values on Figure 6A of the article PDF.

Left: the figure as published. Right: the same figure with
  - every background dot that replay.py reproduces circled in red,
  - the generated value (set.seed(123); runif(), both coordinates) drawn as a black cross,
  - the dots that are not reproduced (the 16 key-gene dots) circled in grey,
  - the nine generating boxes of the recipe outlined and lettered A-I, with a key below.
Also writes a close-up of one category. Writes overlays/figure_6_overlay.png and
overlays/figure_6_zoom_meRIP_UP_mRNA_UP.png. Needs PyMuPDF, NumPy and matplotlib. Run replay.py first:
it writes compare.csv.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3389--fmicb.2026.1828985.pdf"
DOTS = HERE / "Frontiers-in-Microbiology-2026-PMC13222974-10.3389--fmicb.2026.1828985-porcine-m6a-gene-scatter.csv"
OUT = HERE / "overlays"
ZOOM = 6  # render scale (pixels per pt)
TOL_PT = {"4": 0.01, "other": 0.05}
XR = {"UP": (1.2, 3.5), "NS": (-0.9, 0.9), "Down": (-3.5, -1.2)}
YR = {"UP": (0.6, 2.5), "NS": (-0.45, 0.45), "Down": (-2.5, -0.6)}
ORDER = [(m, r) for m in ("UP", "NS", "Down") for r in ("UP", "NS", "Down")]
RED = "#d62728"


def render(page, clip, zoom):
    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    axes = list(csv.DictReader(open(HERE / "axes.csv")))
    fx = np.polyfit([float(a["tick_pt"]) for a in axes if a["axis"] == "x"],
                    [float(a["tick_label"]) for a in axes if a["axis"] == "x"], 1)   # value = b*pt + a
    fy = np.polyfit([float(a["tick_pt"]) for a in axes if a["axis"] == "y"],
                    [float(a["tick_label"]) for a in axes if a["axis"] == "y"], 1)
    to_x = lambda v: (v - fx[1]) / fx[0]
    to_y = lambda v: (v - fy[1]) / fy[0]
    cmp_ = {(r["category"], r["dot"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    pts = []
    for r in csv.DictReader(open(DOTS, encoding="utf-8")):
        p = {"kind": r["kind"], "x": float(r["x_pt"]), "y": float(r["y_pt"]), "ok": False}
        c = cmp_.get((r["category"], r["dot"])) if r["kind"] == "background" else None
        if c:
            dx, dy = float(c["mRNA_log2FC_diff"]) / fx[0], float(c["meRIP_log2FC_diff"]) / fy[0]
            tol = TOL_PT["4" if r["path_items"] == "4" else "other"]
            p["ok"] = abs(dx) <= tol and abs(dy) <= tol
            p["gx"], p["gy"] = to_x(float(c["mRNA_log2FC_generated"])), to_y(float(c["meRIP_log2FC_generated"]))
            p["err"] = max(abs(dx), abs(dy))
            p["cat"] = r["category"]
        pts.append(p)
    rep = [p for p in pts if p["ok"]]
    non = [p for p in pts if not p["ok"]]
    page = fitz.open(str(PDF))[9]
    # crop: the plot panel with its axis titles and legend
    clip = fitz.Rect(60, 76, 366, 254)
    img = render(page, clip, ZOOM)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]
    w_in = 8.0
    h_in = w_in * clip.height / clip.width + 1.9
    fig, ax2 = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=120)
    for a in ax2:
        a.imshow(img, extent=ext, interpolation="lanczos")
        a.set_xlim(clip.x0, clip.x1)
        a.set_ylim(clip.y1, clip.y0)
        a.axis("off")
    ax2[0].set_title("Figure 6A as published", fontsize=12)
    ax2[1].set_title(f"Figure 6: {len(rep)} of {len(pts)} dots reproduced by R set.seed(123); runif()", fontsize=12)
    a = ax2[1]
    a.scatter([p["x"] for p in non], [p["y"] for p in non], s=40, facecolors="none", edgecolors="0.45", linewidths=0.8)
    a.scatter([p["x"] for p in rep], [p["y"] for p in rep], s=26, facecolors="none", edgecolors=RED, linewidths=0.8)
    a.scatter([p["gx"] for p in rep], [p["gy"] for p in rep], s=12, marker="+", color="black", linewidths=0.6)
    key_lines = []
    for k, (m, r) in enumerate(ORDER):
        letter = "ABCDEFGHI"[k]
        x0, x1, y0, y1 = to_x(XR[m][0]), to_x(XR[m][1]), to_y(YR[r][1]), to_y(YR[r][0])   # PDF y grows downwards
        a.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=RED, lw=0.5, ls=(0, (3, 2)), alpha=0.7))
        a.text(x0 + 0.8, y0 + 0.6, letter, color=RED, fontsize=8, fontweight="bold", va="top", ha="left")
        p0 = 10101 + 40 * k
        key_lines.append(f"{letter} draws {p0}-{p0 + 39}: x {XR[m][0]:g} + {XR[m][1] - XR[m][0]:.2g} u, "
                         f"y {YR[r][0]:g} + {YR[r][1] - YR[r][0]:.2g} u")
    handles = [Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
               Line2D([], [], ls="", marker="+", color="black", label="generated value"),
               Line2D([], [], ls="", marker="o", mfc="none", mec="0.45", label="published dot, not reproduced"),
               Line2D([], [], color=RED, lw=0.7, ls="--", label="generating box of one category (A-I)")]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=10, frameon=False, bbox_to_anchor=(0.5, 0.005))
    worst_pt = max(p["err"] for p in rep)
    fig.text(0.5, 0.075, f"largest |published - generated| among reproduced dots: {worst_pt:.4f} pt "
             f"({worst_pt * abs(fx[0]):.4f} mRNA, {worst_pt * abs(fy[0]):.4f} meRIP log2FC units)",
             ha="center", fontsize=9, color="0.3")
    for c in range(3):
        fig.text(0.04 + 0.32 * c, 0.20, "\n".join(key_lines[3 * c:3 * c + 3]), fontsize=9, family="monospace",
                 va="top", ha="left", color="0.15")
    fig.subplots_adjust(left=0.005, right=0.995, top=0.94, bottom=0.25, wspace=0.02)
    fig.savefig(OUT / "figure_6_overlay.png")
    plt.close(fig)

    # close-up of one category
    sel = [p for p in rep if p["cat"] == "meRIP_UP_mRNA_UP"]
    zc = fitz.Rect(to_x(1.2) - 6, to_y(2.5) - 6, to_x(3.5) + 6, to_y(0.6) + 6)
    zimg = render(page, zc, 28)
    fz, az = plt.subplots(figsize=(9, 9 * zc.height / zc.width + 0.7), dpi=110)
    az.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    az.scatter([p["x"] for p in sel], [p["y"] for p in sel], s=190, facecolors="none", edgecolors=RED, linewidths=1.0)
    az.scatter([p["gx"] for p in sel], [p["gy"] for p in sel], s=70, marker="+", color="black", linewidths=0.9)
    az.set_xlim(zc.x0, zc.x1)
    az.set_ylim(zc.y1, zc.y0)
    az.axis("off")
    az.set_title("Figure 6A, box A (meRIP_UP_mRNA_UP), close-up: red ring = published dot, "
                 "black + = 1.2 + 2.3 u (x), 0.6 + 1.9 u (y)", fontsize=8)
    fz.tight_layout()
    fz.savefig(OUT / "figure_6_zoom_meRIP_UP_mRNA_UP.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
