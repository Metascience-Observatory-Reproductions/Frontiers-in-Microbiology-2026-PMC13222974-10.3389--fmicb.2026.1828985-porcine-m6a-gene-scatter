# Reproducing data in "Landscape of N⁶-methyladenosine (m⁶A) methylation in porcine cells identifies candidate genes associated with porcine epidemic diarrhea virus infection" with a random number generator

**Summary**
- The 180 small "Background Genes" dots of Figure 6A (nine legend categories of 20 dots) are reproduced in **both coordinates** (360 values) by R's `set.seed(123)` followed by `runif()` draws 10101-10460.
- The recipe is plain: per category, `runif(20, lo, hi)` for mRNA log2FC (x), then `runif(20, lo, hi)` for meRIP log2FC (y), with round bounds such as 1.2 to 3.5 and 0.6 to 2.5 that were recovered from the dots themselves.
- The paper presents the plot as the integrated MeRIP-seq / RNA-seq result ("A total of 16 genes were identified with both differential methylation and differential expression", Figure 6 caption). It does not say that the background dots are simulated or illustrative.
- The 16 large key-gene dots are **not** generated: 13 of the 16 Table 3 genes sit on their Table 3 coordinates to within 0.0005, which also checks the axis calibration.

## Paper

Xia Dong, Yue Zhang, Ying Wang, Cheng Wang, Ao Zhou. "Landscape of N⁶-methyladenosine (m⁶A) methylation in porcine cells identifies candidate genes associated with porcine epidemic diarrhea virus infection". *Frontiers in Microbiology* 17, article 1828985 (2026).
DOI: [10.3389/fmicb.2026.1828985](https://doi.org/10.3389/fmicb.2026.1828985). Europe PMC: [PMC13222974](https://europepmc.org/article/PMC/PMC13222974). Licence: CC BY 4.0.

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 6A (page 10 of the article PDF) is a scatter plot with mRNA (log2FC) on the x axis and meRIP (log2FC) on the y axis. It draws 16 large labelled "Key Genes (16)" dots in four colours and, in pale colours, "Background Genes" in nine categories named `meRIP_{UP,NS,Down}_mRNA_{UP,NS,Down}` (the legend text is drawn as outlines in the PDF; the names were read from the printed figure). The dots are vector shapes, so their positions can be read exactly; `extract_figure_points.py` does so and writes the CSV of this repository (196 dots: 180 background, 16 key). The axis ticks give the calibration (largest tick residual 0.0001 axis units).

What the paper says (Results, "Association analysis of m6A methylation and gene expression after PEDV infection"): "To investigate the coregulatory relationship between transcript levels and m6A methylation in porcine cells in response to PEDV infection, this study performed an integrated analysis of MeRIP-seq data and RNA-seq data. The results showed that only 16 differentially methylated and expressed genes (AMDHD1, CPM, DCTPP1, GIMAP1, GVIN1, HERC6, LOC100522040, LOC106510546, NFAT5, PIM3, PPARGC1B, RASSF2, SAPCD2, URB2, XRRA1, and ZC3HAV1L) were identified (Figure 6A and Table 3)."

Figure 6 caption: "(A) Venn diagram shows the overlap between differentially expressed methylated genes (DMGs) identified by MeRIP-seq and differentially expressed genes (DEGs) identified by RNA-seq. A total of 16 genes were identified with both differential methylation and differential expression." (The panel itself is a scatter plot, not a Venn diagram.) Data availability statement: "The datasets presented in this study can be found in online repositories. The names of the repository/repositories and accession number(s) can be found at: https://ngdc.cncb.ac.cn/omix/release/OMIX014191, OMIX014191."

The only wording about illustrative material refers to panel C: "Representative Integrative Genomics Viewer (IGV) tracks showing m6A peaks of the candidate genes are provided as illustrative examples (Figure 6C)". Nothing in the Methods, the captions or the Data availability statement mentions simulated, random or placeholder values for panel A; the one use of "randomly" ("The enriched mRNA was then randomly fragmented", Methods) concerns RNA fragmentation. The Methods give the cut-offs for differential peaks (exomePeak: "adjusted p-value <0.05 and |log2(fold change)| ≥1") and genes (DESeq: "|log2(fold change) >1| and p-value of <0.05").

## Finding

The program below generates every claimed value (180 dots, 360 coordinates). It is R, the language whose generator the stream follows.

```r
set.seed(123)
invisible(runif(10101))                       # 10101 draws are used before the first dot
xr <- list(UP = c(1.2, 3.5), NS = c(-0.9, 0.9), Down = c(-3.5, -1.2))      # mRNA log2FC
yr <- list(UP = c(0.6, 2.5), NS = c(-0.45, 0.45), Down = c(-2.5, -0.6))    # meRIP log2FC
background <- data.frame()
for (m in c("UP", "NS", "Down")) for (r in c("UP", "NS", "Down")) {
  x <- runif(20, xr[[m]][1], xr[[m]][2])      # 20 draws
  y <- runif(20, yr[[r]][1], yr[[r]][2])      # the next 20 draws
  background <- rbind(background, data.frame(category = paste0("meRIP_", r, "_mRNA_", m), dot = 1:20,
                                             mRNA_log2FC = x, meRIP_log2FC = y))
}
print(nrow(background))
```

- **Ranges.** Uniform. mRNA log2FC: UP 1.2 to 3.5, NS -0.9 to 0.9, Down -3.5 to -1.2. meRIP log2FC: UP 0.6 to 2.5, NS -0.45 to 0.45, Down -2.5 to -0.6. The nine categories are the combinations, in legend order (mRNA state outer, meRIP state inner).
- **Stream positions.** Seed 123, draws 10101-10460 (0-based), one program run: for each category 20 consecutive draws give x and the next 20 give y (40 per category, no gap). Each dot's *k*-th draw belongs to the *k*-th dot of its category in the order the PDF draws them. Draws 0-10100 are not accounted for.
- **Derived columns.** None.
- **Tolerance.** A dot's position has no printed digits (PDF coordinates carry about 0.001 pt). A dot counts as reproduced when both coordinates are within 0.01 pt of the generated value (0.0006 mRNA and 0.0008 meRIP units), or within 0.05 pt for the 8 dots that overlapping shapes cut into polygons (their box centre shifts). The largest difference is 0.0384 pt (a cut dot); the 360 values differ by at most 0.0023 (mRNA) and 0.0015 (meRIP) axis units. These differences are position noise, not a fit: the bounds are not fitted either (check 2).
- **The kit below.** "Generator details" lists the screen's nine x-axis blocks and counts "0 of N" because its tolerance is a printed rounding step (about 1e-8) for float32 page coordinates, which dots in a PDF do not have. With a tolerance in points, the same blocks reproduce, and so do the y values drawn between them (draws 10121-10140, 10161-10180 and so on).
- **What the paper says.** It presents the plot as results and does not say the background dots are simulated.

Run `python replay.py` (NumPy only; also writes `compare.csv`). Last line printed:

`180 of 180 background dots of Figure 6A (both coordinates) within tolerance of set.seed(123) runif() draws`

`Rscript replay.R` prints the same last line from R itself.

## Published vs generated values

Values read from the PDF (published) and generated, in axis units, first and last dot of each category (`compare.csv` has all 180 rows with exact values and differences):

<table>
<tr><th rowspan="2">category</th><th rowspan="2">dot</th><th rowspan="2">draws (x, y)</th><th colspan="2">mRNA log2FC (x axis)</th><th colspan="2">meRIP log2FC (y axis)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>meRIP_UP_mRNA_UP</td><td>1</td><td>10101, 10121</td><td>1.7958</td><td>1.7959</td><td>2.4381</td><td>2.4381</td></tr>
<tr><td>meRIP_UP_mRNA_UP</td><td>20</td><td>10120, 10140</td><td>2.1044</td><td>2.1044</td><td>1.7652</td><td>1.7652</td></tr>
<tr><td>meRIP_NS_mRNA_UP</td><td>1</td><td>10141, 10161</td><td>1.4457</td><td>1.4457</td><td>0.2426</td><td>0.2427</td></tr>
<tr><td>meRIP_NS_mRNA_UP</td><td>20</td><td>10160, 10180</td><td>3.0389</td><td>3.0390</td><td>0.1941</td><td>0.1941</td></tr>
<tr><td>meRIP_Down_mRNA_UP</td><td>1</td><td>10181, 10201</td><td>1.5412</td><td>1.5412</td><td>-1.7860</td><td>-1.7860</td></tr>
<tr><td>meRIP_Down_mRNA_UP</td><td>20</td><td>10200, 10220</td><td>2.5801</td><td>2.5802</td><td>-1.3478</td><td>-1.3478</td></tr>
<tr><td>meRIP_UP_mRNA_NS</td><td>1</td><td>10221, 10241</td><td>0.2384</td><td>0.2384</td><td>1.1206</td><td>1.1206</td></tr>
<tr><td>meRIP_UP_mRNA_NS</td><td>20</td><td>10240, 10260</td><td>0.3241</td><td>0.3242</td><td>0.9655</td><td>0.9655</td></tr>
<tr><td>meRIP_NS_mRNA_NS</td><td>1</td><td>10261, 10281</td><td>0.5592</td><td>0.5593</td><td>0.4398</td><td>0.4399</td></tr>
<tr><td>meRIP_NS_mRNA_NS</td><td>20</td><td>10280, 10300</td><td>0.1690</td><td>0.1690</td><td>-0.2144</td><td>-0.2144</td></tr>
<tr><td>meRIP_Down_mRNA_NS</td><td>1</td><td>10301, 10321</td><td>0.5601</td><td>0.5624</td><td>-1.8480</td><td>-1.8465</td></tr>
<tr><td>meRIP_Down_mRNA_NS</td><td>20</td><td>10320, 10340</td><td>0.7453</td><td>0.7453</td><td>-0.9295</td><td>-0.9295</td></tr>
<tr><td>meRIP_UP_mRNA_Down</td><td>1</td><td>10341, 10361</td><td>-1.4266</td><td>-1.4266</td><td>1.0562</td><td>1.0563</td></tr>
<tr><td>meRIP_UP_mRNA_Down</td><td>20</td><td>10360, 10380</td><td>-2.4571</td><td>-2.4571</td><td>2.1710</td><td>2.1711</td></tr>
<tr><td>meRIP_NS_mRNA_Down</td><td>1</td><td>10381, 10401</td><td>-1.7152</td><td>-1.7152</td><td>-0.0737</td><td>-0.0737</td></tr>
<tr><td>meRIP_NS_mRNA_Down</td><td>20</td><td>10400, 10420</td><td>-1.5284</td><td>-1.5284</td><td>-0.3481</td><td>-0.3480</td></tr>
<tr><td>meRIP_Down_mRNA_Down</td><td>1</td><td>10421, 10441</td><td>-2.2893</td><td>-2.2893</td><td>-2.3787</td><td>-2.3787</td></tr>
<tr><td>meRIP_Down_mRNA_Down</td><td>20</td><td>10440, 10460</td><td>-1.9822</td><td>-1.9821</td><td>-1.2260</td><td>-1.2260</td></tr>
</table>

## Figure overlays

Red ring: published dot that `replay.py` reproduces; black `+`: the generated value; grey ring: published dot that is not reproduced (the 16 key-gene dots); dashed boxes A-I: the generating box of each category.

![Figure 6: 180 of 196 points reproduced](overlays/figure_6_overlay.png)

Figure 6 of Dong et al. 2026 (CC BY 4.0), with markers added.

![Figure 6, box A close-up: 20 of 20 points reproduced](overlays/figure_6_zoom_meRIP_UP_mRNA_UP.png)

Figure 6 of Dong et al. 2026 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Dots read.** 180 background dots (20 in each of the nine categories) and 16 key-gene dots; 8 background dots are cut into polygons by overlapping shapes.
2. **Recipe from the dots alone.** A least-squares fit of each category's 20 x values (and 20 y values) on the 20 draws it is claimed to use returns bounds equal to the round numbers above (for example 1.200 to 3.500 and 0.600 to 2.500) with a largest residual of 0.0022 axis units, without assuming them.
3. **Controls.** The same recipe with seeds 1-200 (except 123) reproduces at most 0 of 180 dots; seed 123 with the start moved by -50 to +50 draws (except 0) reproduces at most 0 of 180. A scan of every marker group of 12 or more on all pages of the PDF against the first 30000 draws of seed 123 (`screen/scan_pdf_dots.py`, output in `screen/scan_pdf_dots.txt`) finds only this group of Figure 6A.
4. **Key-gene dots are data-like.** 13 of the 16 Table 3 genes have a key dot at their (mRNA logFC, MeRIP logFC) within 0.0005. Three do not: CPM, PIM3 and URB2 have no dot at their Table 3 position. Two green dots carry URB2's mRNA logFC (1.0176) with meRIP log2FC -2.35 and -2.26, whereas Table 3 lists +1.174 for URB2; SAPCD2's position is occupied by two dots.
5. **Cut-offs.** All 16 Table 3 genes have |logFC| of at least 1 on both axes (smallest 1.005). Among the 180 background dots, 67 have |mRNA log2FC| ≥ 1 and |meRIP log2FC| ≥ 1, the cut-offs the Methods give for calling a gene differentially methylated and expressed. No background dot lies at 0.9 < |mRNA log2FC| < 1.2 or at 0.45 < |meRIP log2FC| < 0.6, which is the gap between the generating boxes.

## Not explained

- Draws 0-10100 of the stream: no marker group of the PDF matches them (observation 3); what the program used them for is unknown.
- Why the 16 key dots differ from Table 3 (observation 4): the plot may use more than one peak per gene, or a different list; this was not checked.
- Why the Figure 6 caption describes a Venn diagram where the panel is a scatter plot.
- Panel A shows the 180 background dots as "Background Genes" without saying what they stand for. They may be placeholders, an illustration, or something undisclosed; the paper does not say.

## Open checks

- Compare the background dots with the deposited data (OMIX014191, not downloaded): whether any gene has these log2FC pairs.
- Ask for the plotting script, to see what the first 10101 draws and the nine category bounds were for.
- Figures 4A and 5A (volcano plots) were not examined separately: the PDF scan found no matching marker group on any page, but whether those plots are vector graphics was not checked.

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Related reproductions

None. The authors' names (Xia Dong, Yue Zhang, Ying Wang, Cheng Wang, Ao Zhou) were compared with every paper in the other reproduction folders; only single, very common names recur, with no shared affiliation or topic.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper
presents as data or results exactly from a standard random-number generator with a
well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
authors probably used that language), so you do not need to trust any detection tool: run
them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does
not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is
still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10121, 221.15766455839892, 260.032774375965)` | 10101–10120 | 0 of 19 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10161, 221.15795893913844, 260.032621170479)` | 10141–10160 | 0 of 19 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10241, 185.66301834586088, 216.08731509197)` | 10221–10240 | 0 of 19 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10441, 141.71799185341956, 180.592685377495)` | 10421–10440 | 0 of 18 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10319, 185.66333507147158, 216.087391978826)` | 10302–10318 | 0 of 15 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10361, 141.71829390092378, 180.592282979521)` | 10345–10360 | 0 of 16 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10397, 141.71754157661775, 180.593239036589)` | 10381–10396 | 0 of 15 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10271, 185.66367323800986, 216.087035167063)` | 10261–10270 | 0 of 8 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13222974.1/PMC13222974.1.pdf [page 10], x 'p10-fam0' | — (R's generator) | R: `set.seed(123)`, then `runif(10281, 185.6631453195696, 216.087250878194)` | 10272–10280 | 0 of 8 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Frontiers-in-Microbiology-2026-PMC13222974-10.3389--fmicb.2026.1828985-porcine-m6a-gene-scatter.csv` | the 196 dots of Figure 6A read from the PDF, with axis values |
| `axes.csv` | the tick marks used for the axis calibration |
| `table3.csv` | Table 3 of the paper, transcribed |
| `extract_figure_points.py` | reads the dots and ticks from `sources/10.3389--fmicb.2026.1828985.pdf` |
| `replay.py`, `replay.R` | regenerate the 180 dots (NumPy; base R); `replay.py` writes `compare.csv` |
| `compare.csv` | published, generated and difference for every coordinate |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/` | the overlay figures |
| `screen/scan_pdf_dots.py`, `screen/scan_pdf_dots.txt` | scan of all PDF marker groups against the stream |
| `requirements.txt`, `.gitignore` | dependencies; `sources/` (the article PDF) is not published |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python extract_figure_points.py    # optional: needs sources/10.3389--fmicb.2026.1828985.pdf
python replay.py
python checks.py
Rscript replay.R
python make_overlays.py
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "The author(s) declared that financial support was received for this work and/or its publication. This study was supported by the Natural Science Foundation of Hubei Province in China (2025AFB534), the National Key Research and Development Program (2023YFD1300200), and Wuhan Polytechnic University."
