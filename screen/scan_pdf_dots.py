"""Scan every page of the article PDF for runs of plotted markers that equal set.seed(123); runif().

For each page, filled/stroked markers are grouped by size (0.1 pt) and drawn in the order of the PDF;
for the x coordinates and the y coordinates of each group, every window of 12 consecutive markers
(step 6) is correlated with every window of 12 consecutive draws among the first 30000 draws of
R's stream for seed 123. A window of 12 that is an affine function of 12 consecutive draws has
|r| > 0.99995 (chance: about 1e-40). Writes scan_pdf_dots.txt next to this file.

Run (from the repository root):  python screen/scan_pdf_dots.py
"""
import sys
from collections import defaultdict
from pathlib import Path

import fitz
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from replay import r_set_seed, unif_rand  # noqa: E402

PDF = ROOT / "sources" / "10.3389--fmicb.2026.1828985.pdf"
N, L, STEP = 30000, 12, 6


def main():
    u = unif_rand(r_set_seed(123), N)
    W = sliding_window_view(u, L)
    Wc = W - W.mean(1, keepdims=True)
    Wn = Wc / np.linalg.norm(Wc, axis=1, keepdims=True)
    doc = fitz.open(str(PDF))
    lines, n_groups, n_markers = [], 0, 0
    for pno, page in enumerate(doc, 1):
        groups = defaultdict(list)
        for d in page.get_drawings(extended=True):
            if d.get("type") in ("clip", "group"):
                continue
            r = d["rect"]
            if 0.3 <= r.width <= 30 and 0.3 <= r.height <= 30 and 0.5 <= r.width / r.height <= 2.0:
                groups[(round(r.width, 1), round(r.height, 1))].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        for key, pts in sorted(groups.items()):
            if len(pts) < L:
                continue
            n_groups += 1
            n_markers += len(pts)
            pts = np.array(pts)
            for ax, v in (("x", pts[:, 0]), ("y", pts[:, 1])):
                hits = []
                for s in range(0, len(v) - L + 1, STEP):
                    c = v[s:s + L] - v[s:s + L].mean()
                    nrm = np.linalg.norm(c)
                    if nrm == 0:
                        continue
                    r_ = Wn @ (c / nrm)
                    j = int(np.abs(r_).argmax())
                    if abs(r_[j]) > 0.99995:
                        hits.append((s, j))
                if hits:
                    lines.append(f"page {pno} markers {key[0]}x{key[1]} pt, {len(v)} of them, {ax}: "
                                 f"windows (marker index, draw index) {hits}")
    out = [f"{n_groups} marker groups of at least {L} markers on {len(doc)} pages ({n_markers} markers) tested "
           f"against draws 0-{N - 1} of set.seed(123); runif()"]
    out += lines or ["no window matched"]
    (ROOT / "screen" / "scan_pdf_dots.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    main()
