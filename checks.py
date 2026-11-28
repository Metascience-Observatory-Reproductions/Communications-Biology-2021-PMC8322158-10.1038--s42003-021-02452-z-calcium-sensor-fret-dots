"""Consistency checks on the plotted dots of Figure 1d; they need no generator beyond NumPy's seed-5489 stream.

Run:  python checks.py              (numpy only; reads the CSV files written by extract_figure_points.py)
      python checks.py --all-dots   (also scans every other dot family of pages 4-7 of the article PDF;
                                     needs pymupdf and sources/10.1038--s42003-021-02452-z.pdf; a few minutes)
"""

import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from replay import DATA, HERE, TOL, load_groups

VARIANTS = ["cp157", "cp173", "cp174", "cp175", "cp176", "cp177"]
PT_PER_PCT = 1 / 0.759475                      # y_pt per % FRET efficiency (axis calibration of the extraction)

rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
val = {}
for r in rows:
    val.setdefault((r["colour"], r["variant"]), []).append(float(r["value"]))
groups = load_groups()
matched = {(g["colour"], g["variant"]): g for g in groups}
stream = np.random.RandomState(5489).random_sample(6000)


def windows(u, n=10, stride=1):
    idx = np.arange(len(u) - (n - 1) * stride)[:, None] + stride * np.arange(n)[None, :]
    return u[idx]


def free_fit_residuals(y, u):
    """Largest |residual| (%) of the least-squares line y ~ a + b * u over every window of u."""
    U = windows(u, len(y))
    Um = U - U.mean(1, keepdims=True)
    ym = np.asarray(y) - np.mean(y)
    b = (Um * ym).sum(1) / (Um ** 2).sum(1)
    return np.abs(ym[None, :] - b[:, None] * Um).max(1)


print("1. What was read from the PDF")
axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
y = np.array([float(a["tick_y_pt"]) for a in axes]); v = np.array([float(a["tick_label"]) for a in axes])
b, a = np.polyfit(y, v, 1)
print(f"   {len(rows)} dots in {len(val)} groups of {sorted({len(x) for x in val.values()})[0]} (6 variants x green/yellow); "
      f"y axis from 3 ticks: value = {a:.4f} + {b:.6f} * y_pt, largest tick residual {np.abs(a + b * y - v).max():.5f} %")

print("\n2. Reproduced groups: dots against their stream window")
for g in groups:
    first, n = int(g["first_draw"]), int(g["n"])
    y10 = val[(g["colour"], g["variant"])]
    gen = float(g["lo"]) + (float(g["hi"]) - float(g["lo"])) * stream[first:first + n]
    print(f"   {g['colour']:6s} {g['variant']}: draws {first}-{first + n - 1}, lo {g['lo']}, hi {g['hi']}; "
          f"largest |published - generated| {np.abs(np.array(y10) - gen).max():.5f} % "
          f"({np.abs(np.array(y10) - gen).max() * PT_PER_PCT:.4f} pt; tolerance {TOL} %)")
used = sorted((int(g["first_draw"]), int(g["first_draw"]) + int(g["n"]) - 1) for g in groups)
gaps = [(e + 1, s2 - 1) for (s, e), (s2, e2) in zip(used, used[1:])]
print("   draws used:", ", ".join(f"{s}-{e}" for s, e in used))
print("   draws between the used blocks:", ", ".join(f"{s}-{e} ({e - s + 1})" for s, e in gaps))

print("\n3. How special is a window? Free least-squares line (a + b u) through the ten dots, every window of seed 5489's first 6000 draws")
for (colour, variant), g in matched.items():
    r = free_fit_residuals(val[(colour, variant)], stream)
    order = np.argsort(r)
    print(f"   {colour:6s} {variant}: best window {order[0]} (largest residual {r[order[0]]:.5f} %), "
          f"next best {r[order[1]]:.3f} % at window {order[1]}")
print("   control: the same free fit for the six reproduced groups against the first 3000 draws of seeds 0-99 (not 5489)")
best = defaultdict(lambda: 1e9)
for seed in range(100):
    if seed == 5489:
        continue
    u = np.random.RandomState(seed).random_sample(3000)
    for key in matched:
        best[key] = min(best[key], free_fit_residuals(val[key], u).min())
print("   smallest residual over those 100 seeds, per group:", ", ".join(f"{k[0][0]}{k[1][2:]} {x:.3f}%" for k, x in best.items()))

print("\n4. Error bars of Figure 1d (s.e.m. caps) against mean +/- s.e.m. of the plotted dots")
bars = {(r["colour"], r["variant"]): r for r in csv.DictReader(open(HERE / "errorbars.csv", encoding="utf-8"))}
for colour in ("green", "yellow"):
    for variant in VARIANTS:
        d = np.array(val[(colour, variant)])
        mean, sem = d.mean(), d.std(ddof=1) / np.sqrt(len(d))
        bu, bl = float(bars[(colour, variant)]["cap_upper_value"]), float(bars[(colour, variant)]["cap_lower_value"])
        tag = "reproduced" if (colour, variant) in matched else "not reproduced"
        print(f"   {colour:6s} {variant} ({tag:14s}): bar centre - mean {((bu + bl) / 2 - mean):+.4f} %, "
              f"bar half-length - s.e.m. {((bu - bl) / 2 - sem):+.4f} %")

print("\n5. Groups not reproduced (cp173, cp174, cp175 in both colours), seed 5489, first 6000 draws, free line through the ten dots")
for colour in ("green", "yellow"):
    for variant in ("cp173", "cp174", "cp175"):
        d = val[(colour, variant)]
        r = free_fit_residuals(d, stream)
        rr = free_fit_residuals(d[::-1], stream)
        s = np.sort(d)
        print(f"   {colour:6s} {variant}: best residual in drawing order {r.min():.3f} %, reversed {rr.min():.3f} % "
              f"(a reproduced group reaches about 0.001 %)")
print("   Also screened with rngdetect (all generators of the main index): see screen/unmatched_groups_screen.txt")

if "--all-dots" in sys.argv:
    import fitz
    pdf = HERE / "sources" / "10.1038--s42003-021-02452-z.pdf"
    doc = fitz.open(str(pdf))
    U10 = windows(stream[:4000], 10)

    def best_hit(yv, tol=0.01):
        best = (0, 0)
        for i, j in itertools.combinations(range(10), 2):
            b_ = (yv[j] - yv[i]) / (U10[:, j] - U10[:, i])
            a_ = yv[i] - b_ * U10[:, i]
            hits = (np.abs(a_[:, None] + b_[:, None] * U10 - yv[None, :]) < tol).sum(1)
            k = hits.argmax()
            best = max(best, (int(hits[k]), int(k)))
        return best

    print("\n6. Every other dot family of pages 4-7 (filled circles, drawing order, y axis; 10 consecutive dots; "
          ">= 6 of 10 on one line a + b u within 0.01 pt in the first 4000 draws of seed 5489)")
    for pno in range(3, 7):
        fams = defaultdict(list)
        n = 0
        for d in doc[pno].get_drawings(extended=True):
            if d.get("type") in ("clip", "group"):
                continue
            n += 1
            r = d["rect"]
            if d["type"] == "f" and "".join(i[0] for i in d["items"]) == "cccc" and abs(r.width - r.height) < 0.05:
                fams[(round(r.width, 1), tuple(round(c, 1) for c in d["fill"]))].append((r.y0 + r.y1) / 2)
        for key, ys in fams.items():
            if len(ys) < 10:
                continue
            hits = [(i, *best_hit(np.array(ys[i:i + 10]))) for i in range(0, len(ys) - 9, 5)]
            hits = [h for h in hits if h[1] >= 6]
            print(f"   page {pno + 1}, circle {key[0]} pt, fill {key[1]}: {len(ys)} dots, "
                  f"{len(hits)} windows with >= 6 of 10 on a seed-5489 line"
                  + (f" (window starts at dot {[h[0] for h in hits]}, best {max(h[1] for h in hits)} of 10)" if hits else ""))

if "--deep" in sys.argv:
    print("\n7. Not-reproduced groups, wider search: free line through the ten dots (drawing order and reversed) at strides 1-20 "
          "over the first 40000 draws of seed 5489, and through the sorted dots against sorted windows of 30000 draws")
    big = np.random.RandomState(5489).random_sample(40000)
    for colour in ("green", "yellow"):
        for variant in ("cp173", "cp174", "cp175"):
            d = np.array(val[(colour, variant)])
            best = (1e9, 0)
            for stride in (1, 2, 3, 4, 5, 6, 8, 10, 20):
                U = windows(big, 10, stride)
                Um = U - U.mean(1, keepdims=True)
                for yy in (d - d.mean(), (d - d.mean())[::-1]):
                    bb = (Um * yy).sum(1) / (Um ** 2).sum(1)
                    best = min(best, (float(np.abs(yy[None, :] - bb[:, None] * Um).max(1).min()), stride))
            U = np.sort(windows(big[:30000], 10), axis=1)
            Um = U - U.mean(1, keepdims=True)
            ys = np.sort(d) - d.mean()
            bb = (Um * ys).sum(1) / (Um ** 2).sum(1)
            srt = float(np.abs(ys[None, :] - bb[:, None] * Um).max(1).min())
            print(f"   {colour:6s} {variant}: best residual {best[0]:.3f} % (stride {best[1]}); sorted {srt:.3f} %")
