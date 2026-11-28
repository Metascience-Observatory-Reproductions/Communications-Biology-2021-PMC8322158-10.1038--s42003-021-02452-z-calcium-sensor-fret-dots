"""Regenerate 60 plotted dots of Figure 1d from a seeded uniform generator and compare them.

Paper: Zhang D., Redington E., Gong Y. "Rational engineering of ratiometric calcium sensors with
bright green and red fluorescent proteins", Communications Biology 4, 924 (2021).
https://doi.org/10.1038/s42003-021-02452-z

The values are the heights of the dots of Figure 1d (FRET efficiency, %, of single cells; six donor
variants, green = Ca2+-resting, yellow = Ca2+-saturated), read from the vector graphics of the article
PDF by extract_figure_points.py and stored in the CSV next to this script. The generator is MATLAB's
default stream, the Mersenne Twister seeded with 5489, which NumPy's legacy RandomState gives too:

    u = np.random.RandomState(5489).random_sample(1186)      # MATLAB: rng('default'); rand(1186,1)
    dots of one variant, in drawing order = lo + (hi - lo) * u[first:first + 10]

with (lo, hi, first) per colour and variant in groups.csv. A dot position in a PDF has no printed
digits: coordinates are stored to 0.001 pt (= 0.00076 %). The comparison therefore uses a tolerance
of TOL = 0.003 % of FRET efficiency (about 0.004 pt; the dot is 2.63 pt wide) instead of a printed
rounding step. lo and hi are the 3-decimal values to which a least-squares fit of the dots comes.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Communications-Biology-2021-PMC8322158-10.1038--s42003-021-02452-z-calcium-sensor-fret-dots.csv"
TOL = 0.003           # % FRET efficiency; see the docstring


def load_groups():
    return list(csv.DictReader(open(HERE / "groups.csv", encoding="utf-8")))


def main():
    dots = list(csv.DictReader(open(DATA, encoding="utf-8")))
    groups = load_groups()
    stream = np.random.RandomState(5489).random_sample(max(int(g["first_draw"]) + int(g["n"]) for g in groups))
    out, worst, ok = [], 0.0, 0
    for g in groups:
        first, n, lo, hi = int(g["first_draw"]), int(g["n"]), float(g["lo"]), float(g["hi"])
        gen = lo + (hi - lo) * stream[first:first + n]
        pub = [r for r in dots if r["colour"] == g["colour"] and r["variant"] == g["variant"]]
        assert len(pub) == n, (g, len(pub))
        for i, (r, v) in enumerate(zip(pub, gen)):
            p = float(r["value"])
            d = p - v
            worst = max(worst, abs(d))
            ok += abs(d) <= TOL
            out.append({"figure": r["figure"], "colour": r["colour"], "variant": r["variant"], "dot": r["dot"],
                        "draw": first + i, "published": r["value"], "generated": repr(float(v)),
                        "diff": "0" if d == 0 else f"{d:.2e}"})
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"{ok} of {len(out)} dots of Figure 1d reproduced by seed 5489 uniform draws "
          f"(largest |published - generated| {worst:.5f} %, tolerance {TOL} %)")
    if ok != len(out):
        sys.exit(1)


if __name__ == "__main__":
    main()
