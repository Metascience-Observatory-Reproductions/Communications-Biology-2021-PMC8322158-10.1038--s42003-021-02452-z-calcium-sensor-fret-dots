"""Read the plotted dots of Figure 1d out of the article PDF and convert them to FRET efficiency (%).

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1038--s42003-021-02452-z.pdf (open access, CC BY 4.0, not redistributed here).
Writes three CSV files that the other scripts read:

  errorbars.csv  the two caps of every s.e.m. error bar (PDF y and value), one row per colour and variant
  axes.csv     the y-axis tick marks of Figure 1d (PDF y coordinate and tick label)
  <name>.csv   one row per plotted dot: colour, variant (x-axis label), dot number, drawing order,
               PDF x and y coordinates (pt) and the FRET efficiency read off the y axis (%)

How it works. Page 4 of the PDF holds Figure 1d (the dot plot "cpCitrine", y axis "FRET efficiency
(%)", six donor variants cp157 ... cp177 on the x axis). Each dot is a filled circle of 4 Bezier
curves, 2.63 pt wide, followed by its black outline. The dot's centre is the centre of its bounding
box. Green dots are the Ca2+-resting state and yellow dots the Ca2+-saturated state (Fig. 1e legend
wording). The dots are listed in the order in which the PDF draws them; ten consecutive dots of one
colour form one variant (the figure says n >= 10 cells per sensor). The y axis is calibrated from its
three tick marks (0, 25, 50): value = a + b * y_pt, fitted by least squares.

Run:  python extract_figure_points.py
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s42003-021-02452-z.pdf"
OUT = HERE / "Communications-Biology-2021-PMC8322158-10.1038--s42003-021-02452-z-calcium-sensor-fret-dots.csv"
AXES = HERE / "axes.csv"
BARS = HERE / "errorbars.csv"

PAGE = 4
VARIANTS = ["cp157", "cp173", "cp174", "cp175", "cp176", "cp177"]
COLOURS = {(0.53, 0.87, 0.53): "green", (0.87, 0.80, 0.53): "yellow"}
CAPS = {(0.13, 0.33, 0.0): "green", (0.47, 0.40, 0.13): "yellow"}   # fill of the error-bar caps
BOX = (255.0, 270.0, 360.0, 350.0)   # x0, y0, x1, y1 of the plotting area of panel d (pt)


def rect_items(page):
    """Drawn items of the page in drawing order: (order, type, ops, rect, fill)."""
    n = 0
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group"):
            continue
        n += 1
        yield n, d["type"], "".join(it[0] for it in d["items"]), d["rect"], d.get("fill")


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    dots, ticks_y, ticks_x, caps = [], {}, [], []
    for order, typ, ops, r, fill in rect_items(page):
        if typ != "f":
            continue
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        if ops == "cccc" and abs(r.width - r.height) < 0.05 and round(r.width, 2) == 2.63 \
                and BOX[0] < cx < BOX[2] and BOX[1] < cy < BOX[3]:
            key = tuple(round(v, 2) for v in fill)
            if key in COLOURS:
                dots.append({"order": order, "colour": COLOURS[key], "x": cx, "y": cy})
        elif ops == "re":
            if 252.7 < r.x0 < 253.0 and 2.0 < r.width < 2.5 and r.height < 0.5 and BOX[1] < cy < BOX[3]:      # y-axis ticks
                ticks_y[round(cy, 1)] = cy
            elif 340 < r.y1 < 348 and abs(r.width - 0.41) < 0.01 and abs(r.height - 2.342) < 0.01:
                ticks_x.append(cx)                                                        # x-axis ticks
            elif r.width > 100 and r.height < 0.5 and 340 < r.y1 < 348:                  # x axis line = 0
                ticks_y["zero"] = cy
            elif 5.5 < r.width < 6.2 and r.height < 1.1 and BOX[0] < cx < BOX[2] and BOX[1] < cy < BOX[3] \
                    and tuple(round(v, 2) for v in fill) in CAPS:                           # s.e.m. caps
                caps.append({"colour": CAPS[tuple(round(v, 2) for v in fill)], "x": cx, "y": cy})
    y50, y25 = sorted(v for k, v in ticks_y.items() if k != "zero")
    ticks = [(y50, 50.0), (y25, 25.0), (ticks_y["zero"], 0.0)]
    b, a = np.polyfit([t[0] for t in ticks], [t[1] for t in ticks], 1)
    print(f"y axis: value = {a:.5f} + {b:.6f} * y_pt; largest tick residual "
          f"{max(abs(a + b * y - v) for y, v in ticks):.5f} %")
    ticks_x = sorted(ticks_x)
    assert len(ticks_x) == 6 and len(dots) == 120, (len(ticks_x), len(dots))
    rows = []
    for colour in ("green", "yellow"):
        ds = sorted((d for d in dots if d["colour"] == colour), key=lambda d: d["order"])
        assert len(ds) == 60
        for k, variant in enumerate(VARIANTS):
            chunk = ds[10 * k:10 * k + 10]
            assert all(abs(d["x"] - ticks_x[k]) < 3.5 for d in chunk), (colour, variant)
            for i, d in enumerate(chunk, 1):
                rows.append({"figure": "Figure 1d", "colour": colour, "variant": variant, "dot": i,
                             "draw_order": d["order"], "x_pt": f"{d['x']:.3f}", "y_pt": f"{d['y']:.4f}",
                             "value": f"{a + b * d['y']:.5f}"})
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(BARS, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["colour", "variant", "cap_upper_y_pt", "cap_lower_y_pt", "cap_upper_value", "cap_lower_value"])
        for colour in ("green", "yellow"):
            for k, variant in enumerate(VARIANTS):
                c = sorted((c["y"] for c in caps if c["colour"] == colour and abs(c["x"] - ticks_x[k]) < 1.0))
                assert len(c) == 2, (colour, variant, c)
                w.writerow([colour, variant, f"{c[0]:.4f}", f"{c[1]:.4f}", f"{a + b * c[0]:.5f}", f"{a + b * c[1]:.5f}"])
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["figure", "page", "tick_y_pt", "tick_label"])
        for y, v in ticks:
            w.writerow(["Figure 1d", PAGE, f"{y:.3f}", f"{v:g}"])
    print(f"wrote {OUT.name}: {len(rows)} dots in 12 groups of 10; wrote {AXES.name}")


if __name__ == "__main__":
    main()
