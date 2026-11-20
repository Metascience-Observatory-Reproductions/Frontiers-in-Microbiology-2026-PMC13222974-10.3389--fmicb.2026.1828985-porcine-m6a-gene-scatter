"""Regenerate the 180 "Background Genes" dots of Figure 6A from R's set.seed(123); runif().

Paper: "Landscape of N6-methyladenosine (m6A) methylation in porcine cells identifies candidate
genes associated with porcine epidemic diarrhea virus infection", Frontiers in Microbiology 2026,
https://doi.org/10.3389/fmicb.2026.1828985

The dots are read from the vector graphics of the article PDF by extract_figure_points.py and
written to the CSV next to this script (columns mRNA_log2FC = x axis, meRIP_log2FC = y axis).
This script regenerates them with NumPy only:

    set.seed(123); invisible(runif(10101))          # 10101 draws used before the first dot
    for mRNA in UP, NS, Down:                       # legend order of the nine categories
      for meRIP in UP, NS, Down:
        x = runif(20, lo_x[mRNA],   hi_x[mRNA])     # 20 draws
        y = runif(20, lo_y[meRIP],  hi_y[meRIP])    # the next 20 draws
    mRNA  : UP 1.2 .. 3.5      NS -0.9 .. 0.9      Down -3.5 .. -1.2
    meRIP : UP 0.6 .. 2.5      NS -0.45 .. 0.45    Down -2.5 .. -0.6

and compares every dot (both coordinates) with the generated value. A dot position in a PDF has no
printed digits: coordinates are stored to about 0.001 pt, and a dot that overlaps a neighbour is
cut into a polygon whose box centre is off by up to 0.05 pt. The comparison therefore uses a
tolerance in page points (0.01 pt for a complete circle, 0.05 pt for a cut one), converted to axis
units with the axis calibration, instead of a printed rounding step. Axis units per pt: x 0.059,
y 0.081, so 0.01 pt is 0.0006 (x) and 0.0008 (y).

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, 32-bit word * 2^-32); `Rscript replay.R` gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Frontiers-in-Microbiology-2026-PMC13222974-10.3389--fmicb.2026.1828985-porcine-m6a-gene-scatter.csv"
TOL_PT = {"4": 0.01, "other": 0.05}     # page points; see the docstring
SEED, SKIP, N_PER = 123, 10101, 20

XR = {"UP": (1.2, 3.5), "NS": (-0.9, 0.9), "Down": (-3.5, -1.2)}      # mRNA log2FC
YR = {"UP": (0.6, 2.5), "NS": (-0.45, 0.45), "Down": (-2.5, -0.6)}    # meRIP log2FC


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def runif(rs, n, lo, hi):
    return lo + (hi - lo) * unif_rand(rs, n)


# ---------------------------------------------------------------- the recipe ---------------
def generate():
    """{category: (x draws start, mRNA log2FC, meRIP log2FC)} for the nine background categories."""
    rs = r_set_seed(SEED)
    unif_rand(rs, SKIP)
    out, pos = {}, SKIP
    for m in ("UP", "NS", "Down"):
        for r in ("UP", "NS", "Down"):
            x = runif(rs, N_PER, *XR[m])
            y = runif(rs, N_PER, *YR[r])
            out[f"meRIP_{r}_mRNA_{m}"] = (pos, x, y)
            pos += 2 * N_PER
    return out


def main():
    gen = generate()
    axes = list(csv.DictReader(open(HERE / "axes.csv")))
    bx = np.polyfit([float(a["tick_pt"]) for a in axes if a["axis"] == "x"],
                    [float(a["tick_label"]) for a in axes if a["axis"] == "x"], 1)[0]
    by = np.polyfit([float(a["tick_pt"]) for a in axes if a["axis"] == "y"],
                    [float(a["tick_label"]) for a in axes if a["axis"] == "y"], 1)[0]
    rows = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if r["kind"] == "background"]
    out, ok, worst_pt = [], 0, 0.0
    per_cat = {}
    for r in rows:
        pos, gx, gy = gen[r["category"]]
        i = int(r["dot"]) - 1
        px, py = float(r["mRNA_log2FC"]), float(r["meRIP_log2FC"])
        dx, dy = px - gx[i], py - gy[i]
        tol = TOL_PT["4" if r["path_items"] == "4" else "other"]
        hit = abs(dx) <= tol * abs(bx) and abs(dy) <= tol * abs(by)
        ok += hit
        c = per_cat.setdefault(r["category"], [0, 0])
        c[0] += hit
        c[1] += 1
        worst_pt = max(worst_pt, abs(dx / bx), abs(dy / by))
        out.append({"category": r["category"], "dot": r["dot"], "path_items": r["path_items"],
                    "stream_position_x": pos + i, "stream_position_y": pos + N_PER + i,
                    "mRNA_log2FC_published": r["mRNA_log2FC"], "mRNA_log2FC_generated": repr(float(gx[i])),
                    "mRNA_log2FC_diff": f"{dx:.2e}",
                    "meRIP_log2FC_published": r["meRIP_log2FC"], "meRIP_log2FC_generated": repr(float(gy[i])),
                    "meRIP_log2FC_diff": f"{dy:.2e}"})
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for cat, (a, n) in per_cat.items():
        print(f"{cat:22s} {a} of {n} dots within tolerance")
    print(f"largest |published - generated| = {worst_pt:.4f} pt (tolerance 0.01 pt, 0.05 pt for cut dots)")
    print(f"\n{ok} of {len(rows)} background dots of Figure 6A (both coordinates) within tolerance of "
          f"set.seed({SEED}) runif() draws")
    sys.exit(0 if ok == len(rows) == 9 * N_PER else 1)


if __name__ == "__main__":
    main()
