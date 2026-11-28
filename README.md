# Reproducing data in "Rational engineering of ratiometric calcium sensors with bright green and red fluorescent proteins" with a random number generator

**Summary**

- The heights of **60 plotted dots in Figure 1d** (six blocks of ten single-cell FRET efficiencies: variants cp157, cp176 and cp177, each in green and yellow) are equal to uniform draws of the Mersenne Twister seeded with 5489, which is MATLAB's default stream. All 60 reproduce to within 0.0016 % FRET efficiency (about 0.002 pt on the page).
- Each block is `lo + (hi - lo) * u` for ten consecutive draws `u`, in the order the PDF draws the dots. The six blocks start at draws 117, 260, 442, 455, 1098 and 1176 of one stream.
- The caption presents the dots as "FRET metrics measured from individual cells". The paper does not say they were simulated or generated.
- The s.e.m. error bars of the figure equal mean ± s.e.m. of the plotted dots, so the figure's summary statistics were computed from these dot positions.
- The other 60 dots of the panel (cp173, cp174, cp175, both colours) are **not** reproduced by any generator tried.

## Paper

Zhang D., Redington E., Gong Y. "Rational engineering of ratiometric calcium sensors with bright green and red fluorescent proteins." *Communications Biology* 2021, 4, article 924.
[doi:10.1038/s42003-021-02452-z](https://doi.org/10.1038/s42003-021-02452-z) · [Europe PMC](https://europepmc.org/article/PMC/PMC8322158).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 1d is a dot plot "cpCitrine", y axis "FRET efficiency (%)", with six donor variants (cp157, cp173, cp174, cp175, cp176, cp177) on the x axis. Each variant has ten green and ten yellow dots, a pair of s.e.m. error bars and a white square. The caption of Figure 1 says: "Dots represent FRET metrics measured from individual cells, while the symbols represent the mean FRET metrics of each variant. All error bars are s.e.m., n ≥ 10 cells for each sensor." The Results describe the screening as: "we expressed candidate sensors in cultured HEK293 cells, then imaged the spectra of individual cells expressing these candidates, and finally quantified the FRET efficiency of the candidate sensors and the quantum yield of the sensors’ component fluorescent proteins". The Data availability statement says: "Source data associated with reproducing the main figures can be found at 10.6084/m9.figshare.14842467" (reference 58 in the article), and: "Other datasets generated during and/or analyzed during the current study are available from the corresponding author on reasonable request." Nothing in the text, captions or Methods mentions simulated, random or generated values for this panel. The only random variable in the article is a Gaussian shot-noise model for SNR calculations.

The values come from the article PDF, not from a spreadsheet: `extract_figure_points.py` reads the 120 filled circles of the panel and the three y-axis ticks (0, 25, 50) from the vector graphics of page 4. Green and yellow follow the colour code in the Figure 1e caption (yellow: Ca²⁺-saturated, green: Ca²⁺-resting), which is assumed to carry over to panel d.

## Finding

The complete program, in MATLAB (runs in GNU Octave):

```matlab
rng('default');                          % Mersenne Twister, seed 5489
u = rand(1186, 1);                       % u(k+1) is draw k of the stream
% FRET efficiency (%) of the dots of Figure 1d, in drawing order
green_cp157  = 0.600  + (11.864 - 0.600)  * u(1177:1186);   % draws 1176-1185
green_cp176  = 4.500  + (9.105  - 4.500)  * u(443:452);     % draws 442-451
green_cp177  = 5.512  + (10.030 - 5.512)  * u(118:127);     % draws 117-126
yellow_cp157 = 23.070 + (29.523 - 23.070) * u(1099:1108);   % draws 1098-1107
yellow_cp176 = 23.778 + (43.465 - 23.778) * u(456:465);     % draws 455-464
yellow_cp177 = 32.123 + (41.897 - 32.123) * u(261:270);     % draws 260-269
disp([green_cp157 yellow_cp157])
```

- **Distribution.** Each block is uniform between `lo` and `hi` (table below). `lo` and `hi` are the three-decimal values of a least-squares fit; only `0.600` and `4.500` are round.
- **Stream positions.** All six blocks come from seed 5489 at draws 117-126, 260-269, 442-451, 455-464, 1098-1107 and 1176-1185. They do not overlap and are not in plot order. The gaps between them hold 133, 172, 3, 633 and 68 unused draws.
- **No derived columns.** The dots are the only values reproduced. The error bars follow from them (observation 4).
- The paper does not say the values were simulated.
- Run `python replay.py` (NumPy only; writes `compare.csv`). It prints:
  `60 of 60 dots of Figure 1d reproduced by seed 5489 uniform draws (largest |published - generated| 0.00155 %, tolerance 0.003 %)`.
  `octave --no-gui --quiet replay.m` prints the same last line.

| block | draws | lo | hi |
|---|---|---|---|
| green cp157 | 1176-1185 | 0.600 | 11.864 |
| green cp176 | 442-451 | 4.500 | 9.105 |
| green cp177 | 117-126 | 5.512 | 10.030 |
| yellow cp157 | 1098-1107 | 23.070 | 29.523 |
| yellow cp176 | 455-464 | 23.778 | 43.465 |
| yellow cp177 | 260-269 | 32.123 | 41.897 |

**Tolerance.** A dot position in a PDF has no printed digits. Coordinates are stored to 0.001 pt (0.00076 % of the axis), so the comparison allows 0.003 % (about 0.004 pt, while a dot is 2.63 pt wide). An automatic replay that uses the figure's float precision as its tolerance reports "0 of 85" for the same match; that number reflects the tolerance, not the fit.

## Published vs generated values

First two and last dot of each block; `compare.csv` has all 60.

<table>
  <thead>
    <tr><th>Variant (colour)</th><th>draws</th><th>dot</th><th>published (% FRET efficiency, read off the axis)</th><th>generated</th><th>published − generated</th></tr>
  </thead>
  <tbody>
    <tr><td>cp157 green</td><td>1176-1185</td><td align="center">1</td><td align="right">11.348</td><td align="right">11.348</td><td align="right">-0.0003</td></tr>
    <tr><td>cp157 green</td><td>1176-1185</td><td align="center">2</td><td align="right">0.959</td><td align="right">0.960</td><td align="right">-0.0001</td></tr>
    <tr><td>cp157 green</td><td>1176-1185</td><td align="center">10</td><td align="right">8.039</td><td align="right">8.039</td><td align="right">-0.0003</td></tr>
    <tr><td>cp176 green</td><td>442-451</td><td align="center">1</td><td align="right">7.575</td><td align="right">7.575</td><td align="right">-0.0005</td></tr>
    <tr><td>cp176 green</td><td>442-451</td><td align="center">2</td><td align="right">8.389</td><td align="right">8.388</td><td align="right">+0.0002</td></tr>
    <tr><td>cp176 green</td><td>442-451</td><td align="center">10</td><td align="right">4.505</td><td align="right">4.505</td><td align="right">-0.0006</td></tr>
    <tr><td>cp177 green</td><td>117-126</td><td align="center">1</td><td align="right">10.012</td><td align="right">10.013</td><td align="right">-0.0001</td></tr>
    <tr><td>cp177 green</td><td>117-126</td><td align="center">2</td><td align="right">5.866</td><td align="right">5.865</td><td align="right">+0.0009</td></tr>
    <tr><td>cp177 green</td><td>117-126</td><td align="center">10</td><td align="right">5.894</td><td align="right">5.893</td><td align="right">+0.0003</td></tr>
    <tr><td>cp157 yellow</td><td>1098-1107</td><td align="center">1</td><td align="right">25.063</td><td align="right">25.063</td><td align="right">-0.0002</td></tr>
    <tr><td>cp157 yellow</td><td>1098-1107</td><td align="center">2</td><td align="right">27.756</td><td align="right">27.756</td><td align="right">+0.0001</td></tr>
    <tr><td>cp157 yellow</td><td>1098-1107</td><td align="center">10</td><td align="right">25.510</td><td align="right">25.510</td><td align="right">-0.0002</td></tr>
    <tr><td>cp176 yellow</td><td>455-464</td><td align="center">1</td><td align="right">38.940</td><td align="right">38.940</td><td align="right">-0.0001</td></tr>
    <tr><td>cp176 yellow</td><td>455-464</td><td align="center">2</td><td align="right">30.127</td><td align="right">30.127</td><td align="right">+0.0006</td></tr>
    <tr><td>cp176 yellow</td><td>455-464</td><td align="center">10</td><td align="right">30.494</td><td align="right">30.494</td><td align="right">-0.0002</td></tr>
    <tr><td>cp177 yellow</td><td>260-269</td><td align="center">1</td><td align="right">32.492</td><td align="right">32.492</td><td align="right">-0.0002</td></tr>
    <tr><td>cp177 yellow</td><td>260-269</td><td align="center">2</td><td align="right">40.775</td><td align="right">40.775</td><td align="right">-0.0001</td></tr>
    <tr><td>cp177 yellow</td><td>260-269</td><td align="center">10</td><td align="right">39.172</td><td align="right">39.172</td><td align="right">-0.0002</td></tr>
  </tbody>
</table>

## Figure overlays

Red ring: published dot the generator reproduces; black `+`: the generated value; grey ring: dot not reproduced.

![Figure 1: 60 of 120 points reproduced](overlays/figure_1_overlay.png)

Figure 1 of Zhang et al. 2021 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Reading the PDF.** 120 dots in 12 groups of 10 (six variants, two colours; the caption says n ≥ 10 cells). The three axis ticks fit a straight line to within 0.0013 %.
2. **Fit quality.** In each reproduced block the largest |published − generated| is 0.0009-0.0016 %, which is the resolution of the PDF coordinates.
3. **Other windows do not fit.** A free straight line through the ten dots, tried at every position of the first 6000 draws of seed 5489, reaches 0.0006-0.0013 % at the matching window and 0.7-2.9 % at the next best. The same free fit against the first 3000 draws of 99 other seeds (0-99 except 5489) never gets below 0.37 % for any of the six groups.
4. **Error bars.** For 11 of the 12 groups the two caps of the s.e.m. bar sit at mean ± s.e.m. of the ten dots (centre and half-length within 0.0015 %). This holds for the reproduced groups and the others.
5. **Other dots of the article.** Every other family of filled circles on pages 4-7 (25 families, 10 consecutive dots at a time, ≥ 6 of 10 on one line within 0.01 pt in the first 4000 draws of seed 5489) gives no window; only the two 2.63 pt families of panel d match (`python checks.py --all-dots`, saved in `screen/other_dots_scan.txt`).
6. **Not-reproduced groups.** For cp173, cp174 and cp175 (both colours) the best free fit leaves 0.5-1.6 % in drawing order or reversed (strides 1-20, first 40 000 draws) and 0.10-0.39 % for sorted dots (30 000 draws), against about 0.001 % for a reproduced group (`python checks.py --deep`, saved in `screen/not_reproduced_deep_search.txt`). A CPU `rngdetect screen` of these six groups against the main index found no hit (`screen/unmatched_groups_screen.txt`).
7. **Statistics.** Figure 1d carries no test statistics and the text gives no per-variant numbers for these dots, so no p-value or mean could be rechecked.

## Not explained

- The six groups for cp173, cp174 and cp175 (60 dots). They may be measured values, or come from a recipe not covered by the generators and layouts tried.
- Why only cp157, cp176 and cp177 reproduce, and why the six blocks sit at draws 117, 260, 442, 455, 1098 and 1176 in no obvious order.
- The yellow cp175 error bar: its centre and half-length differ from the ten dots' mean and s.e.m. by 0.068 %, far more than the other 11 groups. A hidden or differently grouped dot is possible.
- The white squares and the connecting line (a second metric) and the horizontal positions of the dots were not tested.
- The dots reproduced are *positions in a PDF*. How the positions relate to the cells' measurements, and whether the plotted data are the authors' source data, is unknown.

## Open checks

- Compare the Figure 1d values with the source data at 10.6084/m9.figshare.14842467 (not downloaded here).
- Look for a preprint, thesis or other earlier version of the work; none was found in Europe PMC.
- Search the other panels of Figure 1 and the Supplementary Figures with other seeds and generators.

## Technical notes

- The stream is `numpy_legacy:uniform`: `np.random.RandomState(5489).random_sample()`, one 53-bit double per draw (two 32-bit words), identical to MATLAB's `rand` after `rng('default')`. Draw numbers are 0-based.
- The automatic screen listed ten blocks for the panel. Four of them (draws 455-464, 117-126, 260-269 and 1176-1185) repeat draws of another block, and the replay counts every dot once, giving the six blocks above and 60 dots.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF screen, 2026-11-28).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `346.17222696983083 + -14.832619569792385 * np.random.random_sample(1186)` | `rng('default')`, then `346.17222696983083 + -14.832619569792385 * rand(1186, 1)` | 1176–1185 | 0 of 9 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `316.58703151879973 + -8.498939845928023 * np.random.random_sample(1108)` | `rng('default')`, then `316.58703151879973 + -8.498939845928023 * rand(1108, 1)` | 1098–1107 | 0 of 8 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `315.65493929317563 + -25.924791048917154 * np.random.random_sample(465)` | `rng('default')`, then `315.65493929317563 + -25.924791048917154 * rand(465, 1)` | 455–464 | 0 of 8 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `304.6651196959814 + -12.869854722448085 * np.random.random_sample(270)` | `rng('default')`, then `304.6651196959814 + -12.869854722448085 * rand(270, 1)` | 260–269 | 0 of 9 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `341.037056404649 + -6.064205481578123 * np.random.random_sample(452)` | `rng('default')`, then `341.037056404649 + -6.064205481578123 * rand(452, 1)` | 442–451 | 0 of 10 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `339.70375115903425 + -5.948900378434097 * np.random.random_sample(127)` | `rng('default')`, then `339.70375115903425 + -5.948900378434097 * rand(127, 1)` | 117–126 | 0 of 8 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam12' | `np.random.seed(5489)`, then `315.6549319709596 + -25.92479170075522 * np.random.random_sample(465)` | `rng('default')`, then `315.6549319709596 + -25.92479170075522 * rand(465, 1)` | 455–464 | 0 of 8 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam12' | `np.random.seed(5489)`, then `339.7038430995014 + -5.9492526261051735 * np.random.random_sample(127)` | `rng('default')`, then `339.7038430995014 + -5.9492526261051735 * rand(127, 1)` | 117–126 | 0 of 8 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam12' | `np.random.seed(5489)`, then `304.66536806932334 + -12.869844588030052 * np.random.random_sample(270)` | `rng('default')`, then `304.66536806932334 + -12.869844588030052 * rand(270, 1)` | 260–269 | 0 of 9 |
| F1B10 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8322158.1/PMC8322158.1.pdf [page 4], y 'p4-fam11' | `np.random.seed(5489)`, then `346.1722269698309 + -14.832619569792515 * np.random.random_sample(1186)` | `rng('default')`, then `346.1722269698309 + -14.832619569792515 * rand(1186, 1)` | 1177–1185 | 0 of 8 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Communications-Biology-2021-PMC8322158-10.1038--s42003-021-02452-z-calcium-sensor-fret-dots.csv` | the 120 dots of Figure 1d read from the PDF (PDF position and value in %) |
| `groups.csv` | seed, first draw, `lo` and `hi` of each reproduced block |
| `axes.csv`, `errorbars.csv` | y-axis ticks and s.e.m. caps read from the PDF |
| `extract_figure_points.py` | reads the dots, ticks and caps from `sources/10.1038--s42003-021-02452-z.pdf` (not committed) |
| `replay.py`, `replay.m`, `mt19937_seed5489_state.txt` | regenerate the 60 dots (NumPy; MATLAB or Octave) and compare them; the state file seeds Octave |
| `compare.csv` | published, generated and difference for each reproduced dot |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/figure_1_overlay.png` | the overlay figure |
| `screen/` | the dots that are not reproduced and the saved `rngdetect` screen summary; scans of other dot families and of the unreproduced groups |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
python make_overlays.py        # needs sources/10.1038--s42003-021-02452-z.pdf
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgements). "This work was funded by the Beckman Young Investigator Award, the NIH BRAIN Initiative (1UF1NS107678), the National Science Foundation CAREER Award (1847540), the National Science Foundation BRAIN Initiative (NCS-FO 1533598), and the Vallee Young Investigator Award."
