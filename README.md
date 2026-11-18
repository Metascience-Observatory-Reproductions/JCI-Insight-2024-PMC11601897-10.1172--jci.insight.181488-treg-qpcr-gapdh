# Reproducing data in "Dynamic transition of Tregs to cytotoxic phenotype amid systemic inflammation in Graves’ ophthalmopathy" with a random number generator

**Paper.** Liu Z., Ke S.-R., Shi Z.-X., Zhou M., Sun L., Sun Q.-H., Xiao B., Wang D.-L., Huang Y.-J., Lin J.-S., Wang H.-S., Zhang Q.-K., Pan C.-N., Liang X.-W., Chen R.-X., Mao Z., Lin X.-C. "Dynamic transition of Tregs to cytotoxic phenotype amid systemic inflammation in Graves’ ophthalmopathy." *JCI Insight* 2024; 9(22): e181488, published 22 November 2024. [doi:10.1172/jci.insight.181488](https://doi.org/10.1172/jci.insight.181488) · [Europe PMC](https://europepmc.org/article/PMC/PMC11601897). State Key Laboratory of Ophthalmology, Zhongshan Ophthalmic Center, Sun Yat-sen University, Guangzhou, China.

**Dataset.** The Supporting Data Values workbook (`jciinsight-9-181488-s147.xlsx`) contains 32 sheets of underlying numerical values for the paper’s main and supplemental figures. Four sheets—`Fig. 4G_TGFB1`, `Fig. 4G_CTLA4`, `Fig. 4G_KLRC1`, and `Fig. 4G_FGFBP2`—report the quantitative PCR (qPCR) data plotted in Figure 4G under the sheet heading `"Figure 4G-Quantitative PCR (qPCR) results showing the effect of YY1 gene editing on Treg phenotype Transition"`. Each sheet has 324 data rows (Excel rows 3–326) spanning 36 experimental groups (2 donor groups [`H-` healthy, `GO-` Graves’ ophthalmopathy] × 3 `YY1` editing states [`control`, `YY1down`, `YY1up`] × 6 in vitro stimulation conditions [`vehicle`, `TSHR`, `TNFa`, `IFNr`, `TNFa+TSHR`, `IFNr+TSHR`]), with 3 biological samples (`n = 3`) per group and 3 technical-replicate rows per sample, across 10 columns: `Sample Name`, `condition`, `Target Name`, `CT`, `GAPDH`, `△Ct`, `△Ctmean`, `△△Ct`, `2^-△△Ct`, and `normolize(2^-△△Ct)`. `fig4g_qpcr.csv` transcribes all four sheets (1,296 rows).

The Figure 4F–G legend describes these experiments as:

> "(F) Experimental model diagram of the toxic shift of Treg in vitro: Treg were isolated from healthy and GO donors, expanded in culture for 7 days, followed by LV-*YY1* shRNA knockdown or LV-*YY1* overexpression. After 2 days, these cells were treated with TSHR recombinant protein and/or proinflammatory cytokines (TNF-α, IFN-γ) for 48 days. (G) qPCR histogram showed the expression levels of 4 specific genes about the results of Treg cytotoxic transition under different treatment conditions. All intergroup *P* values can be found in Supplemental Table 5. Each group consists of 3 independent samples (each *n* = 3). Data are represented as the median IQR. All experiments were repeated 3 times."

The Methods describe the experimental procedures and data availability:

- **Treg collection and expansion in vitro:** `"Treg from healthy and patients with GO were enriched and expanded as previously described. Cells were then transfected with LV-YY1-shRNA and LV-YY1 (MOI = 20), with 5 μg/mL polybrene added. The medium was replaced 8 hours after transfection. After 2 days, cells received treatments with 25 μg/mL TSHR (Biotechne, 8950-TR), 50 ng/mL TNF-α (Peprotech, 00-01A), and 50 ng/mL IFN-γ (Peprotech, 300-02). RNA was extracted 2 days later."`
- **qPCR:** `"High-quality RNA was extracted using the RNeasy Mini Kit (Qiagen, 74104) following the manufacturer’s instructions. Equal amounts of RNA were combined with specific primers and HiScript II One-Step qPCR SYBR Green Kit reaction solution (Vazyme, Q221) for qPCR, with expression values normalized to GAPDH levels. Primer sequences are provided in Supplemental Table 4."`
- **Statistics:** `"We performed statistical analyses using GraphPad Prism (v.8.0) and R. All data types are nonnormally distributed. Therefore, all statistical analyses are conducted using nonparametric test."`
- **Data availability:** `"All experimental data are available in the Supporting Data Values file."`

## Finding

Across all four `Fig. 4G` sheets (`Fig. 4G_TGFB1`, `Fig. 4G_CTLA4`, `Fig. 4G_KLRC1`, and `Fig. 4G_FGFBP2`), **all 1,296 cells of the `GAPDH` reference Ct column** (`324` rows per sheet, identical across the four sheets) and **all 3,024 cells of the five derived columns** (**4,320 of 4,320 cells** in total) are reproduced by R’s default Mersenne-Twister random-number generator seeded with `set.seed(123)`:

```r
set.seed(123)                        # R default Mersenne-Twister
runif(324)                           # 324 earlier uniform draws (positions 0..323)
gapdh <- round(runif(324, 26.701, 29.001), 3)   # "GAPDH" in all 4 Fig. 4G sheets (positions 324..647)

# For each sheet (with ct = published "CT" column and ref_group = 36 for TGFB1/CTLA4, 1 for KLRC1/FGFBP2):
dct      <- ct - gapdh                                           # "△Ct" (324 cells/sheet)
dct_mean <- colMeans(matrix(dct, nrow = 3))                      # "△Ctmean" (108 cells/sheet)
ddct     <- dct_mean - mean(dct_mean[ref_group_triplets])        # "△△Ct" (108 cells/sheet)
two_ddct <- 2 ^ (-ddct)                                          # "2^-△△Ct" (108 cells/sheet)
norm_val <- two_ddct / mean(two_ddct[ref_group_triplets])        # "normolize(2^-△△Ct)" (108 cells/sheet)
```

- **Distribution and range.** Every `GAPDH` cell in `Fig. 4G_TGFB1`, `Fig. 4G_CTLA4`, `Fig. 4G_KLRC1`, and `Fig. 4G_FGFBP2` (`E3:E326`, 324 rows per sheet = 1,296 cells) equals `round(26.701 + 2.3 * u, 3)`, a continuous uniform distribution on `[26.701, 29.001]` rounded to 3 decimal places (largest difference from the unrounded draw: `4.99e-04`). With width `2.3`, the 324 rounded values constrain the lower endpoint to `lo ∈ [26.700994, 26.701001]`, where `26.701` is the unique 3-decimal value (`hi = 29.001`).
- **Stream positions.** The 324 draws come contiguously from stream positions `324..647` (0-indexed; 1-indexed draws `325..648`) of R’s default `"Mersenne-Twister"` stream after `set.seed(123)`, immediately following one 324-draw block (`0..323`, the exact length of one `Fig. 4G` sheet). If that preceding 324-draw block `u[0:324]` is mapped to `[26.7, 29.0]` and rounded to 3 decimal places (`round(26.7 + 2.3 * u[0:324], 3)`), its minimum is `26.701` (at 0-indexed draw `73`, where `26.7 + 2.3 * u[73] = 26.701437`), matching the lower bound `26.701` of the second 324-draw block (`[26.701, 29.001]`).
- **Derived columns (`3,024` of `3,024` cells).** All five downstream columns in each sheet (`756` cells per sheet × `4` sheets = `3,024` cells) follow from the sheet’s `CT` column and the **rounded 3-decimal** `GAPDH` column to IEEE-754 double precision (`diff = 0` for all `1,296` `△Ct` cells and all `432` `△Ctmean` cells; `max |diff| <= 4.26e-14` across all `432` `△△Ct`, `432` `2^-△△Ct`, and `432` `normolize(2^-△△Ct)` cells). Using the unrounded `GAPDH` draws instead of the 3-decimal rounded values leaves residuals up to `4.99e-04` in `△Ct`. The reference group subtracted in `△△Ct` and divided out in `normolize(2^-△△Ct)` is the last group (Group 35: `GO-YY1up`, `IFNr+TSHR`, Excel rows 318–326) for `Fig. 4G_TGFB1` and `Fig. 4G_CTLA4`, and the first group (Group 0: `H-control`, `vehicle`, Excel rows 3–11) for `Fig. 4G_KLRC1` and `Fig. 4G_FGFBP2`.
- **No simulation disclosure.** Neither the article text, the Figure 4 legend, the Methods, nor the Supporting Data Values workbook states that any qPCR values were simulated or generated.

Run `python replay.py` (NumPy only) or `Rscript replay.R` (base R). Either script regenerates all 4,320 cells across the four sheets and exits non-zero on any mismatch; `replay.py` also writes `compare.csv` and prints:

    4320 of 4320 published cells reproduced (1296 of 1296 GAPDH cells at 3 decimals, 3024 of 3024 derived cells).

### Published vs generated values

First two rows (Excel rows 3–4) and last two rows (Excel rows 324 and 326, showing the final sample triplet’s summary row and final replicate row) of each of the four `Fig. 4G` sheets, built from `compare.csv`. `GAPDH` and `△Ct` are shown to 3 decimal places as printed; the triplet-level derived columns (`△Ctmean`, `△△Ct`, `2^-△△Ct`, `normolize(2^-△△Ct)`) are shown to 4 decimal places. `compare.csv` contains all 1,296 rows (4,320 reproduced cells) with exact unrounded generator outputs (`repr(float)`) and scientific-notation differences.

<table>
  <thead>
    <tr>
      <th rowspan="2">Sheet</th>
      <th rowspan="2">Row</th>
      <th rowspan="2">Sample Name</th>
      <th rowspan="2">condition</th>
      <th colspan="2">GAPDH</th>
      <th colspan="2">△Ct</th>
      <th colspan="2">△Ctmean</th>
      <th colspan="2">△△Ct</th>
      <th colspan="2">2^-△△Ct</th>
      <th colspan="2">normolize(2^-△△Ct)</th>
    </tr>
    <tr>
      <th>published</th><th>generated</th>
      <th>published</th><th>generated</th>
      <th>published</th><th>generated</th>
      <th>published</th><th>generated</th>
      <th>published</th><th>generated</th>
      <th>published</th><th>generated</th>
    </tr>
  </thead>
  <tbody>
    <tr><td align="left">Fig. 4G_TGFB1</td><td align="right">3</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.94</td><td align="right">26.94</td><td align="right">-9.444</td><td align="right">-9.444</td><td align="right">-9.9377</td><td align="right">-9.9377</td><td align="right">-3.3340</td><td align="right">-3.3340</td><td align="right">10.0840</td><td align="right">10.0840</td><td align="right">10.0568</td><td align="right">10.0568</td></tr>
    <tr><td align="left">Fig. 4G_TGFB1</td><td align="right">4</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.779</td><td align="right">26.779</td><td align="right">-9.356</td><td align="right">-9.356</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_TGFB1</td><td align="right">324</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">28.14</td><td align="right">28.14</td><td align="right">-7.041</td><td align="right">-7.041</td><td align="right">-6.7360</td><td align="right">-6.7360</td><td align="right">-0.1323</td><td align="right">-0.1323</td><td align="right">1.0961</td><td align="right">1.0961</td><td align="right">1.0931</td><td align="right">1.0931</td></tr>
    <tr><td align="left">Fig. 4G_TGFB1</td><td align="right">326</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">26.897</td><td align="right">26.897</td><td align="right">-5.981</td><td align="right">-5.981</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_CTLA4</td><td align="right">3</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.94</td><td align="right">26.94</td><td align="right">-10.642</td><td align="right">-10.642</td><td align="right">-10.2943</td><td align="right">-10.2943</td><td align="right">-3.9386</td><td align="right">-3.9386</td><td align="right">15.3329</td><td align="right">15.3329</td><td align="right">15.2895</td><td align="right">15.2895</td></tr>
    <tr><td align="left">Fig. 4G_CTLA4</td><td align="right">4</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.779</td><td align="right">26.779</td><td align="right">-8.842</td><td align="right">-8.842</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_CTLA4</td><td align="right">324</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">28.14</td><td align="right">28.14</td><td align="right">-6.848</td><td align="right">-6.848</td><td align="right">-6.2427</td><td align="right">-6.2427</td><td align="right">0.1131</td><td align="right">0.1131</td><td align="right">0.9246</td><td align="right">0.9246</td><td align="right">0.9220</td><td align="right">0.9220</td></tr>
    <tr><td align="left">Fig. 4G_CTLA4</td><td align="right">326</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">26.897</td><td align="right">26.897</td><td align="right">-5.332</td><td align="right">-5.332</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_KLRC1</td><td align="right">3</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.94</td><td align="right">26.94</td><td align="right">2.77</td><td align="right">2.77</td><td align="right">1.6530</td><td align="right">1.6530</td><td align="right">0.0326</td><td align="right">0.0326</td><td align="right">0.9777</td><td align="right">0.9777</td><td align="right">0.9611</td><td align="right">0.9611</td></tr>
    <tr><td align="left">Fig. 4G_KLRC1</td><td align="right">4</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.779</td><td align="right">26.779</td><td align="right">2.408</td><td align="right">2.408</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_KLRC1</td><td align="right">324</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">28.14</td><td align="right">28.14</td><td align="right">-3.293</td><td align="right">-3.293</td><td align="right">-3.5157</td><td align="right">-3.5157</td><td align="right">-5.1361</td><td align="right">-5.1361</td><td align="right">35.1660</td><td align="right">35.1660</td><td align="right">34.5708</td><td align="right">34.5708</td></tr>
    <tr><td align="left">Fig. 4G_KLRC1</td><td align="right">326</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">26.897</td><td align="right">26.897</td><td align="right">-3.456</td><td align="right">-3.456</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_FGFBP2</td><td align="right">3</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.94</td><td align="right">26.94</td><td align="right">2.92</td><td align="right">2.92</td><td align="right">2.1663</td><td align="right">2.1663</td><td align="right">0.2574</td><td align="right">0.2574</td><td align="right">0.8366</td><td align="right">0.8366</td><td align="right">0.8218</td><td align="right">0.8218</td></tr>
    <tr><td align="left">Fig. 4G_FGFBP2</td><td align="right">4</td><td align="left">H-control</td><td align="left">vehicle</td><td align="right">26.779</td><td align="right">26.779</td><td align="right">3.28</td><td align="right">3.28</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
    <tr><td align="left">Fig. 4G_FGFBP2</td><td align="right">324</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">28.14</td><td align="right">28.14</td><td align="right">-4.575</td><td align="right">-4.575</td><td align="right">-4.2070</td><td align="right">-4.2070</td><td align="right">-6.1159</td><td align="right">-6.1159</td><td align="right">69.3531</td><td align="right">69.3531</td><td align="right">68.1247</td><td align="right">68.1247</td></tr>
    <tr><td align="left">Fig. 4G_FGFBP2</td><td align="right">326</td><td align="left">GO-YY1up</td><td align="left">IFNr+TSHR</td><td align="right">26.897</td><td align="right">26.897</td><td align="right">-2.793</td><td align="right">-2.793</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td><td align="right">—</td></tr>
  </tbody>
</table>

## Supporting observations (`python checks.py`)

1. **Identical 9-row `CT` blocks in `Fig. 4G_FGFBP2` produce different plotted bar heights and p-values solely through the random `GAPDH` draws.**
   - In `Fig. 4G_FGFBP2`, three different 9-row treatment groups contain the **exact same 9 target `CT` values** (`[24.014, 23.87, 24.245, 23.575, 23.784, 23.858, 23.565, 23.163, 24.104]`, mean `23.798`):
     - Group 30 (`GO-control`, `TNFa+TSHR`, Excel rows 273–281)
     - Group 32 (`GO-YY1up`, `TNFa+TSHR`, Excel rows 291–299)
     - Group 35 (`GO-YY1up`, `IFNr+TSHR`, Excel rows 318–326)
   - Because each 9-row group is paired with a different 9-row slice of the `set.seed(123)` `GAPDH` column (group means `27.695`, `28.223`, and `27.884` cycles), subtracting `GAPDH` turns those three identical `CT` vectors into three different sets of `normolize(2^-△△Ct)` values:
     - Group 30 (`GO-control`, `TNFa+TSHR`): `[51.05, 56.26, 57.87]` (mean `55.06`, SD `3.57`)
     - Group 32 (`GO-YY1up`, `TNFa+TSHR`): `[54.46, 104.46, 87.47]` (mean `82.13`, SD `25.42`)
     - Group 35 (`GO-YY1up`, `IFNr+TSHR`): `[60.93, 59.33, 68.12]` (mean `62.80`, SD `4.68`)
   - In the published `FGFBP2` bar plot of Figure 4G, the `GO-YY1 + TNF-α + TSHR` bar (`82.13`) and individual dots (`54.46, 104.46, 87.47`) are ~49% higher than the `GO-control + TNF-α + TSHR` bar (`55.06`) solely because the 9 random `GAPDH` draws in rows 291–299 average `0.527` cycles higher than those in rows 273–281. In Supplemental Table 5 (`pvalue of FGFBP2`), the pairwise comparisons among these three identical-`CT` groups report `p = 0.204534695920555` (`GO-control_TNFA+TSHR` vs `GO-YY1_TNFA+TSHR`), `p = 0.0898535599600613` (`GO-control_TNFA+TSHR` vs `GO-YY1_IFNG+TSHR`), and `p = 0.317512988711537` (`GO-YY1_TNFA+TSHR` vs `GO-YY1_IFNG+TSHR`).
2. **Supplemental Table 5 (`jciinsight-9-181488-s146.xlsx`) p-values follow from the generated values via Welch’s two-sample t-test, and the `KLRC1` sheet is a formatted copy of the `TGFB1` sheet.**
   - Supplemental Table 5 (`jciinsight-9-181488-s146.xlsx`, transcribed in `supplemental_table5_pvalues.csv`) reports $\binom{36}{2} = 630$ pairwise intergroup comparisons per gene (`2,520` rows across four sheets: `pvalue of TGFB1`, `pvalue of CTLA4`, `pvalue of KLRC1`, `pvalue of FGFBP2`).
   - Although the Methods ("Statistics") state `"All data types are nonnormally distributed. Therefore, all statistical analyses are conducted using nonparametric test"` and the Figure 4G legend states `"Data are represented as the median IQR"`, a two-sided Mann-Whitney U test on $n = 3$ vs $n = 3$ with distinct observations can take only the discrete values $\{0.1, 0.2, 0.4, 0.7, 1.0\}$. Instead, recomputing all 630 pairwise comparisons using a two-sided **Welch two-sample t-test** (`t.test()` in R, `equal_var=False`) on the 3 `normolize(2^-△△Ct)` values per group reproduces **630 of 630** unadjusted `p` values in `pvalue of TGFB1` (`max |diff| = 8.46e-10`), **630 of 630** in `pvalue of CTLA4` (`max |diff| = 1.02e-09`), and **630 of 630** in `pvalue of FGFBP2` (`max |diff| = 1.75e-09`), or **1,890 of 1,890** across the three sheets.
   - In the fourth sheet, `pvalue of KLRC1`, every row has `.y. = "TGFb"` instead of `"KLRC1"`, and **all 630 of 630** `p` values equal the `pvalue of TGFB1` column formatted to 9 characters (`round(p, 9)` for the 617 rows with `p >= 1e-4`, and 3-significant-digit scientific notation `X.XXe-05` for the 13 rows with `p < 1e-4`; `max |diff|` from unrounded `TGFB1` = `4.46e-08`), whereas Welch’s t-test on `Fig. 4G_KLRC1` matches only 1 of 630 pairs within `1e-5`.
3. **Technical replicates show no biological-sample clustering in `GAPDH` or `CT`.**
   - Each 9-row group in `Fig. 4G` represents 3 biological samples (`n = 3`), each measured in 3 technical-replicate rows that are averaged in `△Ctmean` (108 3-row sample triplets in total).
   - Because `GAPDH` is i.i.d. uniform across all 324 rows, the within-sample SD across the 3 technical replicates of a single biological sample has mean `0.655` cycles (median `0.637`, range `0.073–1.238`), while the SD of the 108 sample means is `0.352` cycles (one-way ANOVA across the 108 3-row samples: $F(107, 216) = 0.738, p = 0.961$).
   - A nested ANOVA comparing between-sample variance (2 df per group × 36 groups = 72 df) against within-sample technical-replicate variance (6 df per group × 36 groups = 216 df) inside each 9-row treatment group of the target `CT` columns similarly yields $F(72, 216) = 1.144$ ($p = 0.231$) for `Fig. 4G_TGFB1`, $F(72, 216) = 0.998$ ($p = 0.492$) for `Fig. 4G_CTLA4`, $F(72, 216) = 1.356$ ($p = 0.050$) for `Fig. 4G_KLRC1`, and $F(72, 216) = 1.357$ ($p = 0.049$) for `Fig. 4G_FGFBP2`.
4. **`R set.seed(123)` stream bounds, rounding propagation, and preceding 324-draw block.**
   - With width fixed at `2.3`, the 324 published 3-decimal `GAPDH` values constrain the lower bound of `runif(324, lo, lo + 2.3)` to `lo ∈ [26.700994, 26.701001]`, uniquely selecting the 3-decimal endpoints `(26.701, 29.001)`.
   - Mapping the preceding 324 draws `u[0:324]` of `set.seed(123)` by `round(26.7 + 2.3 * u[0:324], 3)` produces a minimum of `26.701` (at 0-indexed draw `73`, where `u[73] = 0.00062477` and `26.7 + 2.3 * u[73] = 26.701437`) and a maximum of `28.987`.
   - Computing `△Ct = CT - GAPDH` from the rounded 3-decimal `GAPDH` values gives `max |diff| = 0.00e+00` across all 1,296 rows, whereas using unrounded `GAPDH` (`26.701 + 2.3 * u[324:648]`) leaves `max |diff| = 4.99e-04`.
   - In Supplemental Table 4 (`jciinsight-9-181488-s145.xlsx`, qPCR primer sequences), the human `KLRC1` forward primer (`"5'-GTTTTCGTTGCTGCCTCTTTG-3'"`) and reverse primer (`"5'-GTTTTCGTTGCTGCCTCTTTG-3'"`) are identical.

## Published Figure 4G

The four bar-and-dot panels of published Figure 4G (`TGFB1`, `CTLA4`, `KLRC1`, `FGFBP2`, 36 bars and 108 individual data points per panel) are plotted directly from the `normolize(2^-△△Ct)` column of the four `Fig. 4G` sheets—which depends on the `set.seed(123)` `GAPDH` draws—with bar heights at the 3-sample group means and error bars at ±1 SD (despite the figure legend stating `"Data are represented as the median IQR"`). For example, in `FGFBP2`, the three dots for `GO-YY1 + TNF-α + TSHR` lie at `54.46`, `104.46` (just above the `100` y-axis tick), and `87.47`, with the bar at `82.13`.

## Not explained

- **The four target `CT` columns (`324` rows per sheet) in `Fig. 4G_TGFB1`, `Fig. 4G_CTLA4`, `Fig. 4G_KLRC1`, and `Fig. 4G_FGFBP2`.** Screening each 324-row `CT` column and its 9-row, 18-row, 54-row, and 162-row sub-blocks with `rngdetect --gpu --deep` (24 generator families × 1,104 seeds, plus R and NumPy seed sweeps up to $10^6$) did not identify a generator match. All `1,296` `CT` values terminate at $\le 3$ decimal places (unlike the qPCR sheets `Fig. 2H` and `Fig. S5N` in the same workbook, where 140 of 144 reference `GAPDH`/`Actin` values are unrounded IEEE-754 single-precision floats with up to 15 decimal digits, such as `30.44873809814453`). The `CT` columns could be hand-entered or rounded measurements, or outputs of an unindexed generator or transformation.
- **What the first 324 draws (`0..323`) of `set.seed(123)` were used for.** They do not appear in `jciinsight-9-181488-s147.xlsx`. Because 324 is the exact row count of a `Fig. 4G` sheet and `min(round(26.7 + 2.3 * u[0:324], 3)) == 26.701` equals the lower bound of the second 324-draw call `runif(324, 26.701, 29.001)`, the first 324 draws may have been an earlier draft or another column generated in the same R session.
- **The other 28 sheets in `jciinsight-9-181488-s147.xlsx`.** No column or group sub-block in the remaining 28 sheets matched any indexed generator or seed in `rngdetect`.

## Open checks

- Compare the raw qPCR cycler export files (`.eds` / `.rdml` / `.xls`) for Figure 4G against the 3-decimal `CT` and `GAPDH` columns in `jciinsight-9-181488-s147.xlsx` and against the single-precision (`float32`) qPCR exports in `Fig. 2H` and `Fig. S5N`.
- Check the original R script used to compute the Welch t-test tables in Supplemental Table 5 (`jciinsight-9-181488-s146.xlsx`) and the `GAPDH` column in `Fig. 4G`.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-11).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Gemini 4 Argon, Google Antigravity); `replay.py` fails unless every published cell is reproduced.

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | jciinsight-9-181488-s147.xlsx [Fig. 4G_CTLA4], column 'GAPDH' | — (R's generator) | R: `set.seed(123)`, then `runif(648, 26.701, 29.001)` | 324–647 | 324 of 324 |
| F2B1 | jciinsight-9-181488-s147.xlsx [Fig. 4G_FGFBP2], column 'GAPDH' | — (R's generator) | R: `set.seed(123)`, then `runif(648, 26.701, 29.001)` | 324–647 | 324 of 324 |
| F3B1 | jciinsight-9-181488-s147.xlsx [Fig. 4G_KLRC1], column 'GAPDH' | — (R's generator) | R: `set.seed(123)`, then `runif(648, 26.701, 29.001)` | 324–647 | 324 of 324 |
| F4B1 | jciinsight-9-181488-s147.xlsx [Fig. 4G_TGFB1], column 'GAPDH' | — (R's generator) | R: `set.seed(123)`, then `runif(648, 26.701, 29.001)` | 324–647 | 324 of 324 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | the paper, the dataset, the generating recipe, supporting observations, what is not explained, status |
| `fig4g_qpcr.csv` | the four `Fig. 4G` sheets (`Fig. 4G_TGFB1`, `Fig. 4G_CTLA4`, `Fig. 4G_KLRC1`, `Fig. 4G_FGFBP2`; 1,296 rows) transcribed from `jciinsight-9-181488-s147.xlsx` |
| `supplemental_table5_pvalues.csv` | the four pairwise p-value sheets (2,520 rows) transcribed from `jciinsight-9-181488-s146.xlsx` (Supplemental Table 5) |
| `replay.py` | regenerates the 4,320 `GAPDH` and derived cells with pure NumPy, writes `compare.csv`, and exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R (`set.seed(123)`) |
| `checks.py` | internal consistency checks (`Fig. 4G_FGFBP2` identical `CT` blocks, Supplemental Table 5 Welch t-tests and `KLRC1` copy, replicate ANOVA, stream bounds) |
| `compare.csv` | published value, generated value (exact unrounded float) and diff (published − generated), written by `replay.py` |
| `requirements.txt` | Python dependencies (`numpy`, `scipy`) |
| `sources/` | downloaded article files and supplementary workbooks for local reference; not committed (see `.gitignore`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

    pip install -r requirements.txt
    python replay.py
    python checks.py
    Rscript replay.R
    cd rngdetect_replay_kit && python replay.py && Rscript replay.R

**Funding stated** (Acknowledgments). "This study was supported by the National Natural Science Foundation of China (81721003). The funding body had no role in study design, analysis of data, writing of the manuscript, or the decision to submit the manuscript for publication."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
