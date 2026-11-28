"""Overlay the generated values on Figure 1 (panel d) of the article PDF.

Left: the figure as published. Right: the same crop with
  - a red ring around every dot that replay.py reproduces,
  - a black + at the generated value (lo + (hi - lo) * u of the seed-5489 stream), drawn at the dot's own
    x position and at the y position of the generated value on the figure's axis,
  - a grey ring around every dot that is not reproduced,
  - each reproduced group labelled with its draws and constants.

Writes overlays/figure_1_overlay.png. Needs PyMuPDF, NumPy and matplotlib; run replay.py first
(it writes compare.csv) and save the article PDF as sources/10.1038--s42003-021-02452-z.pdf.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s42003-021-02452-z.pdf"
DOTS = HERE / "Communications-Biology-2021-PMC8322158-10.1038--s42003-021-02452-z-calcium-sensor-fret-dots.csv"
OUT = HERE / "overlays"
ZOOM = 6  # render scale (pixels per pt)
PAGE = 4
RED = "#d62728"


def main():
    OUT.mkdir(exist_ok=True)
    gen = {(r["colour"], r["variant"], r["dot"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    groups = {(g["colour"], g["variant"]): g for g in csv.DictReader(open(HERE / "groups.csv"))}
    ticks = list(csv.DictReader(open(HERE / "axes.csv")))
    b, a = np.polyfit([float(t["tick_y_pt"]) for t in ticks], [float(t["tick_label"]) for t in ticks], 1)  # value = a + b * y_pt
    d = []
    for r in csv.DictReader(open(DOTS)):
        g = gen.get((r["colour"], r["variant"], r["dot"]))
        y_gen = (float(g["generated"]) - a) / b if g else None          # y position (pt) of the generated value
        d.append({"colour": r["colour"], "variant": r["variant"], "x": float(r["x_pt"]), "y": float(r["y_pt"]),
                  "y_gen": y_gen, "diff": float(g["diff"]) if g else None})
    page = fitz.open(str(PDF))[PAGE - 1]
    xs, ys = [r["x"] for r in d], [r["y"] for r in d]
    clip = fitz.Rect(min(xs) - 46, min(ys) - 18, max(xs) + 17, max(ys) + 28)
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    img = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]

    sim = [r for r in d if r["y_gen"] is not None]
    other = [r for r in d if r["y_gen"] is None]
    xy = lambda rows, k="y": ([r["x"] for r in rows], [r[k] for r in rows])

    w_in = 7.0 * clip.width / max(clip.width, clip.height) + 0.4
    h_in = 7.0 * clip.height / max(clip.width, clip.height) + 1.0
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=200)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title("Figure 1d as published", fontsize=10)
    axes[1].set_title(f"Figure 1d: {len(sim)} of {len(d)} dots reproduced by seed 5489 uniform draws", fontsize=10)
    ax = axes[1]
    ax.scatter(*xy(other), s=22, facecolors="none", edgecolors="0.5", linewidths=0.6)
    ax.scatter(*xy(sim), s=26, facecolors="none", edgecolors=RED, linewidths=0.8)
    ax.scatter(*xy(sim, "y_gen"), s=12, marker="+", color="black", linewidths=0.7)
    for (colour, variant), g in groups.items():
        col = [r for r in sim if (r["colour"], r["variant"]) == (colour, variant)]
        lab = f"draws {g['first_draw']}-{int(g['first_draw']) + int(g['n']) - 1}\n{float(g['lo']):g} + {float(g['hi']) - float(g['lo']):.3f} u"
        cx = float(np.mean([r["x"] for r in col]))
        ha, off = {"cp157": ("center", 0), "cp176": ("right", 8), "cp177": ("left", -3)}[variant]
        y_at = min(r["y"] for r in col) - 4 if colour == "yellow" else min(r["y"] for r in col) - 3
        if colour == "green":      # above the green dots of the variant, below the yellow ones
            y_at = min(r["y"] for r in col) - 3
        ax.annotate(lab, (cx + off, y_at), ha=ha, va="bottom", fontsize=5.2, color=RED,
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec=RED, lw=0.3, alpha=0.9))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.5", label="published dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=7.5, frameon=False)
    worst = max(abs(r["diff"]) for r in sim)
    fig.text(0.5, 0.045, f"largest |published - generated| in this figure: {worst:.5f} % FRET efficiency",
             ha="center", fontsize=7, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1, wspace=0.03)
    fig.savefig(OUT / "figure_1_overlay.png")
    plt.close(fig)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
