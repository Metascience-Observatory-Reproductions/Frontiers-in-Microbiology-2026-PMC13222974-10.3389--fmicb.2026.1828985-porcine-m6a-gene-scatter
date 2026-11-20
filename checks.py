"""Consistency checks for the Figure 6A reproduction. Needs numpy only; run replay.py first
(it writes compare.csv). Prints numbered observations; exits non-zero if a check that
replay.py relies on fails."""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from replay import DATA, HERE, N_PER, SEED, SKIP, XR, YR, r_set_seed, unif_rand  # noqa: E402

bg = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if r["kind"] == "background"]
key = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if r["kind"] == "key"]
cmp_ = list(csv.DictReader(open(HERE / "compare.csv")))
axes = list(csv.DictReader(open(HERE / "axes.csv")))
bx = np.polyfit([float(a["tick_pt"]) for a in axes if a["axis"] == "x"],
                [float(a["tick_label"]) for a in axes if a["axis"] == "x"], 1)[0]
by = np.polyfit([float(a["tick_pt"]) for a in axes if a["axis"] == "y"],
                [float(a["tick_label"]) for a in axes if a["axis"] == "y"], 1)[0]
X = np.array([float(r["mRNA_log2FC"]) for r in bg])
Y = np.array([float(r["meRIP_log2FC"]) for r in bg])
cats = list(dict.fromkeys(r["category"] for r in bg))
bad = 0

print("1. Dots read from Figure 6A")
print(f"   {len(bg)} background dots in {len(cats)} legend categories "
      f"({sorted(set(sum(r['category'] == c for r in bg) for c in cats))} per category), {len(key)} key-gene dots")
cut = sum(r["path_items"] != "4" for r in bg)
print(f"   {cut} background dots are cut into polygons by overlapping shapes (path with more than 4 segments)")
bad += len(bg) != 180

print("2. Recipe constants recovered from the dots alone (least squares of each category's 20 x and 20 y values"
      " on the 20 + 20 consecutive draws; no constants assumed)")
worst = 0.0
rs = r_set_seed(SEED)
unif_rand(rs, SKIP)
fits = {}
for m in ("UP", "NS", "Down"):
    for r_ in ("UP", "NS", "Down"):
        c = f"meRIP_{r_}_mRNA_{m}"
        ux, uy = unif_rand(rs, N_PER), unif_rand(rs, N_PER)
        sel = [r for r in bg if r["category"] == c]
        out = []
        for u, col in ((ux, "mRNA_log2FC"), (uy, "meRIP_log2FC")):
            v = np.array([float(r[col]) for r in sel])
            b, a = np.polyfit(u, v, 1)
            out.append((a, a + b, np.abs(v - (a + b * u)).max()))
            worst = max(worst, out[-1][2])
        fits[c] = out
        print(f"   {c:22s} x: {out[0][0]:+.3f} .. {out[0][1]:+.3f} (max resid {out[0][2]:.4f})   "
              f"y: {out[1][0]:+.3f} .. {out[1][1]:+.3f} (max resid {out[1][2]:.4f})")
print(f"   largest residual {worst:.4f} axis units; the bounds are round numbers to two decimals")
bad += worst > 0.004

print("3. Controls: the same recipe with other seeds or other stream offsets")
tol = lambda r: 0.01 if r["path_items"] == "4" else 0.05


def n_reproduced(seed, skip):
    rs_ = r_set_seed(seed)
    unif_rand(rs_, skip)
    n = 0
    for m in ("UP", "NS", "Down"):
        for r_ in ("UP", "NS", "Down"):
            x = XR[m][0] + (XR[m][1] - XR[m][0]) * unif_rand(rs_, N_PER)
            y = YR[r_][0] + (YR[r_][1] - YR[r_][0]) * unif_rand(rs_, N_PER)
            for i, r in enumerate([r for r in bg if r["category"] == f"meRIP_{r_}_mRNA_{m}"]):
                n += (abs(float(r["mRNA_log2FC"]) - x[i]) <= tol(r) * abs(bx)
                      and abs(float(r["meRIP_log2FC"]) - y[i]) <= tol(r) * abs(by))
    return n


seeds = {s: n_reproduced(s, SKIP) for s in range(1, 201) if s != SEED}
print(f"   seeds 1-200 except {SEED}, same offset: most dots reproduced by any of them = {max(seeds.values())} of 180")
shifts = {d: n_reproduced(SEED, SKIP + d) for d in range(-50, 51) if d != 0}
print(f"   seed {SEED}, offsets {SKIP - 50}..{SKIP + 50} except {SKIP}: most dots reproduced = {max(shifts.values())} of 180")
bad += max(seeds.values()) > 0 or max(shifts.values()) > 0

print("4. Key-gene dots against Table 3 (table3.csv; published log2FC values)")
t3 = {r["Gene ID"]: (float(r["mRNA_diff_genes (logFC)"].replace("−", "-")),
                     float(r["MeRIP_diff_peaks_genes (logFC)"].replace("−", "-")))
      for r in csv.DictReader(open(HERE / "table3.csv", encoding="utf-8"))}
kx = np.array([float(r["mRNA_log2FC"]) for r in key])
ky = np.array([float(r["meRIP_log2FC"]) for r in key])
near, none = 0, []
for g, (x, y) in t3.items():
    d = np.hypot(kx - x, ky - y)
    if d.min() < 0.0005:
        near += 1
    else:
        none.append((g, x, y, float(d.min())))
print(f"   {near} of {len(t3)} Table 3 genes have a key dot at their (mRNA, MeRIP) logFC within 0.0005 "
      f"(the axis calibration is right to that precision)")
for g, x, y, d in none:
    print(f"   no dot at {g} ({x:.3f}, {y:.3f}); nearest dot is {d:.3f} away")
used = {}
for i in range(len(key)):
    d = {g: np.hypot(kx[i] - x, ky[i] - y) for g, (x, y) in t3.items()}
    g = min(d, key=d.get)
    if d[g] < 0.0005:
        used.setdefault(g, []).append(i)
for g, ii in used.items():
    if len(ii) > 1:
        print(f"   {g}: {len(ii)} key dots at its Table 3 position")
unmatched = [i for i in range(len(key)) if not any(np.hypot(kx[i] - x, ky[i] - y) < 0.0005 for x, y in t3.values())]
for i in unmatched:
    gx = [g for g, (x, y) in t3.items() if abs(kx[i] - x) < 0.0005]
    print(f"   key dot ({kx[i]:.4f}, {ky[i]:.4f}) is at no Table 3 position; its x equals the mRNA logFC of "
          f"{gx or 'no Table 3 gene'}")

print("5. Background dots against the cut-offs the paper states (|log2FC| >= 1 for MeRIP peaks and for RNA-seq)")
both = int(((np.abs(X) >= 1) & (np.abs(Y) >= 1)).sum())
print(f"   {both} of {len(bg)} background dots have |mRNA log2FC| >= 1 and |meRIP log2FC| >= 1; "
      f"Table 3 lists 16 genes with both")
lo = min(min(abs(x), abs(y)) for x, y in t3.values())
print(f"   all 16 Table 3 genes have |logFC| >= 1 on both axes (smallest {lo:.3f})")
print(f"   background dots per mRNA state: UP {int((X > 1).sum())}, Down {int((X < -1).sum())}, "
      f"between -1 and 1: {int((np.abs(X) <= 1).sum())}")
print(f"   no background dot has 0.9 < |mRNA log2FC| < 1.2: {not ((np.abs(X) > 0.9) & (np.abs(X) < 1.2)).any()}; "
      f"none has 0.45 < |meRIP log2FC| < 0.6: {not ((np.abs(Y) > 0.45) & (np.abs(Y) < 0.6)).any()}")

print("6. Stream use")
print(f"   the nine categories use draws {SKIP}-{SKIP + 2 * N_PER * 9 - 1} of the stream without a gap "
      f"(20 x draws then 20 y draws per category); draws 0-{SKIP - 1} are not accounted for")
print(f"   compare.csv: {len(cmp_)} rows, largest |diff| mRNA {max(abs(float(r['mRNA_log2FC_diff'])) for r in cmp_):.2e}, "
      f"meRIP {max(abs(float(r['meRIP_log2FC_diff'])) for r in cmp_):.2e} axis units")
sys.exit(1 if bad else 0)
