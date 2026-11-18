# Reproducing data in "Large-scale experimental evidence of carbon-mediated N and P co-amplification in proglacial soils" with a random number generator

**Summary**
- Two columns of the Source Data workbook's "CK treatment" sheet are reproduced exactly: **TP** (total phosphorus, g/kg) and **TN** (total nitrogen, g/kg), **180 of 180 cells**, 90 rows each.
- Both are consecutive blocks of one stream: R's `set.seed(0)` followed by `rnorm()`, TP at draws 4770-4859 and TN at draws 27090-27179, each rescaled as `round(mean + sd * z, 3)`.
- The paper presents these columns as measurements: TP "determined using an inductively coupled plasma atomic emission spectrometer" and TN "measured using an elemental analyzer", from 90 field plots. It does not mention simulation. Table 1's TP and TN entries are this sheet's means and SDs.
- The other 13 columns of the sheet, and the other four 90-row sheets, are not reproduced. TP and TN are nearly uncorrelated with those columns (|r| at most 0.22), which are strongly correlated with one another.

## Paper

Sun H., Yu D., Zhou J., Chen Y. "Large-scale experimental evidence of carbon-mediated N and P co-amplification in proglacial soils." *Nature Communications* 2025; 16: 7028.
[doi:10.1038/s41467-025-62425-2](https://doi.org/10.1038/s41467-025-62425-2) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC12314028).

## Dataset

The Data availability statement says "Source data are provided with this paper. They are available as data files in the Supplementary_Information.pdf and Source Data file.xlsx." The workbook (`41467_2025_62425_MOESM4_ESM.xlsx`) has one sheet per treatment ("CK treatment", "N addition treatment", "P addition treatment", "combined N and P addition", "Natural soil"), each with 90 rows, plus "soil property data" (10 rows) and "Statistical parameters". `PMC12314028-proglacial-soil-tp-tn.csv` is the CK treatment sheet (15 columns, 90 rows); `transcribe.py` writes it and the other sheets as CSV.

The Methods describe a three-year N and P addition experiment in which "we randomly allocated over 90 plots per treatment as replicates" (this refers to allocating plots to treatments) and "This design also ensured the collection of 90 replicate samples per treatment (a total of 270 samples for the three treatments) by the end of the experiment." Soil analysis: "TOC and TN in the soil were measured using an elemental analyzer (Elementar Vario EL)", and "the concentrations of Fe, Al, and TP were determined using an inductively coupled plasma atomic emission spectrometer (ICP-AES, American Leeman Labs Profile)". Table 1 ("Early-stage soil properties in the deglaciated area of the Hailuogou Glacier under natural conditions") has the footnote "The sample size for the determination of soil pH, total organic carbon (TOC), total nitrogen (TN) and total phosphorus (TP) is all 90, while the sample size for the determination of the remaining indicators is 10." Fig. 1 is described as "n = 90 plot replications per treatment". The paper does not say that any value was simulated or randomly generated.

## Finding

Reproduced in R, the recipe is:

```r
set.seed(0)
invisible(rnorm(4770))                       # 53 blocks of 90 draws; no published column
TP <- round(rnorm(90, 1.386, 0.07625), 3)    # CK treatment, column TP, rows 1-90
invisible(rnorm(22230))                      # 247 blocks of 90 draws; no published column
TN <- round(rnorm(90, 0.085, 0.01536), 3)    # CK treatment, column TN, rows 1-90
```

- **Stream positions.** TP starts at draw 4770 = 53 x 90 and TN at draw 27090 = 301 x 90, both whole blocks of 90 draws. `checks.py` item 5 searches every window of 90 draws among the first 300,000: TP's best window has |r| = 1.0000 and TN's 0.9998, against 0.50 and 0.45 for the next best window anywhere.
- **Distribution.** Normal. The printed TP values have mean 1.3768 and SD 0.0780, the TN values 0.0854 and 0.0159.
- **Parameters.** Several (mean, sd) pairs reproduce all 90 values: TP mean 1.38597-1.38601, and at 1.386 an sd of 0.07622-0.07629; TN mean 0.08496-0.08501, and at 0.085 an sd of 0.01536-0.01537 (`checks.py` item 7). The roundest pair is shown above. The pairs are not claimed to be the authors' numbers.
- **Rounding.** Each printed value is the generated one rounded to 3 decimals; the largest |published - generated| is 4.96e-04 (half a step is 5e-04).

Run `python replay.py` (NumPy only, writes `compare.csv`) or `Rscript replay.R` (base R). Both exit non-zero on any mismatch. `replay.py` prints:

    TP: 90 of 90 values reproduced (stream positions 4770-4859, round(1.386 + 0.07625 * z, 3))
    TN: 90 of 90 values reproduced (stream positions 27090-27179, round(0.085 + 0.01536 * z, 3))

    180 of 180 values reproduced (TP and TN of the CK treatment sheet; see README for the other columns).

## Published vs generated values

First and last rows of both columns; `compare.csv` has all 90 rows. Generated values are shown rounded as printed, and `diff` is published minus the unrounded generated value (g/kg).

<table>
<tr><th rowspan="2">Row</th><th colspan="3">TP (g/kg)</th><th colspan="3">TN (g/kg)</th></tr>
<tr><th>published</th><th>generated</th><th>diff</th><th>published</th><th>generated</th><th>diff</th></tr>
<tr><td>1</td><td>1.365</td><td>1.365</td><td>1.91e-05</td><td>0.099</td><td>0.099</td><td>-3.19e-04</td></tr>
<tr><td>2</td><td>1.177</td><td>1.177</td><td>9.44e-05</td><td>0.101</td><td>0.101</td><td>2.42e-04</td></tr>
<tr><td>3</td><td>1.392</td><td>1.392</td><td>2.79e-05</td><td>0.081</td><td>0.081</td><td>3.37e-04</td></tr>
<tr><td>4</td><td>1.337</td><td>1.337</td><td>2.41e-04</td><td>0.109</td><td>0.109</td><td>-8.90e-05</td></tr>
<tr><td>87</td><td>1.440</td><td>1.440</td><td>-3.67e-04</td><td>0.087</td><td>0.087</td><td>-1.34e-05</td></tr>
<tr><td>88</td><td>1.380</td><td>1.380</td><td>-4.22e-04</td><td>0.099</td><td>0.099</td><td>-2.70e-04</td></tr>
<tr><td>89</td><td>1.415</td><td>1.415</td><td>4.68e-04</td><td>0.109</td><td>0.109</td><td>3.36e-04</td></tr>
<tr><td>90</td><td>1.339</td><td>1.339</td><td>-3.69e-04</td><td>0.074</td><td>0.074</td><td>-2.78e-04</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Table 1 is the CK sheet.** The CK sheet's means and SDs round to Table 1's pH 8.43 +/- 0.17, TOC 2.11 +/- 0.60, TN 0.09 +/- 0.02 and TP 1.38 +/- 0.08. The Natural soil sheet does not (for example TP 1.36 +/- 0.09, pH 8.39 +/- 0.16). The 10-row "soil property data" sheet gives Table 1's Fe, Al, moisture, bulk density and grain-size entries (the temperature entry as 11.79 +/- 1.39 against the printed 11.8 +/- 1.4).
2. **The "Statistical parameters" sheet matches the columns.** Its means and SDs equal those recomputed from the columns for all 69 columns of the five 90-row sheets (rounded as printed).
3. **TP and TN stand apart in the CK sheet.** The other 13 columns have 78 pairwise correlations with median |r| 0.56 (range 0.16-0.97, for example cbbL and mRNA-cbbL 0.97, DOC and TOC 0.96). TP's |r| with those columns has median 0.13 and maximum 0.22; TN's median 0.16 and maximum 0.20; TP vs TN is -0.06.
4. **Fig. 1's regression statements hold.** On the CK sheet (n = 90) AP vs ammonium N has p = 2.4e-21 and AP vs NOx-N p = 2.6e-10 (the paper: p < 0.001), while AP vs TP (p = 0.073), TN vs ammonium N (0.078), TN vs NOx-N (0.064) and TN vs TP (0.55) are above 0.05, as the Results say.
5. **No other column is a window of this stream.** Each of the other 65 columns of the five sheets was compared with every 90-draw window of 300,000 `rnorm` and `runif` draws of `set.seed(0)`: best |r| 0.55 and 0.54, chance level. The original screen's records (`screen/run_meta.json`, `screen/findings.v2.json`) show that it searched 548 numeric columns and rows of the workbook against 1,104 seeds (first 16,000 draws of each generator family) and flagged only TP.
6. **Natural soil TP and TN follow the same blocks, loosely.** They correlate with the same stream blocks at r = 0.950 (TP) and 0.917 (TN), but the best straight-line fit leaves residuals up to 0.050 and 0.013, against a printed step of 0.001, so they are not reproduced. Row by row, Natural soil columns correlate with the CK columns at r = 0.80-0.95.

## Not explained

- **The other 13 columns of the CK sheet** (ammonium N, Nase, nifH, cbbL, DOC, amoA, NOx-N, LMWOA, AP, pH, gcd, mRNA-cbbL, TOC), and all columns of the other four 90-row sheets, are not reproduced by any generator we searched (`checks.py` item 5; the original screen in `screen/`). They are strongly inter-correlated. They could be real measurements, or generated some other way that we did not find (another seed, a correlated or non-normal construction, a different tool).
- **Natural soil TP and TN** (see item 6). A relation between the Natural soil and CK sheets is unexplained.
- **The 4,770 draws before TP and 22,230 between TP and TN.** If one program drew both columns, those draws went to something that is not a published column here. We found no match for them.
- **Non-round parameters.** The (mean, sd) that reproduce TP and TN are narrow ranges; why a column with sample mean 1.3768 would use mean 1.386 is not known.
- **The tool.** The Methods name IBM SPSS Statistics 21, Origin 2022 and AMOS 21.0, not R. The stream is R's default; whether the authors or a tool used R is not stated.

## Open checks

- Whether Fig. 1 and the other figures are plotted from the CK sheet (the figures were not digitised).
- The laboratory records behind the ICP-AES TP and elemental-analyzer TN measurements, which the authors could supply.
- An earlier version of the dataset (thesis, preprint): a web search by title and author found none.
- The 10-row "soil property data" columns are too short to test against a generator.

## Technical notes

- R's `set.seed(0)` scrambles the seed (50 rounds of `69069 * s + 1`, then 625 words) and loads the Mersenne Twister at position 624. `rnorm` uses inversion: two uniforms per normal, `qnorm((floor(2^27 * u1) + u2) / 2^27)` (algorithm AS 241). `replay.py` implements this with NumPy's raw MT19937 words and agrees with R 4.3.3's `rnorm` to 3.3e-16 over the first 30,000 draws.
- The `rngdetect` screen indexes only the first 16,000 draws of each seed, so it flagged TP (draw 4770) but could not reach TN (draw 27090). TN was found by extending the search to 300,000 draws.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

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
| F1B1 | 41467_2025_62425_MOESM4_ESM.xlsx [CK treatment], column 'g/kg' | — (R's generator) | R: `set.seed(0)`, then `rnorm(4860, 1.386, 0.07626)` | 4770–4859 | 90 of 90 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC12314028-proglacial-soil-tp-tn.csv` | the "CK treatment" sheet, transcribed (15 columns, 90 rows) |
| `natural_soil.csv`, `n_addition.csv`, `p_addition.csv`, `n_p_addition.csv` | the other 90-row sheets |
| `soil_property_data.csv`, `statistical_parameters.csv` | the 10-row sheet and the summary-statistics sheet (long form) |
| `transcribe.py` | writes the CSVs from the workbook in `sources/` (needs openpyxl) |
| `replay.py` | regenerates TP and TN with NumPy only; writes `compare.csv`; exits non-zero on a mismatch |
| `replay.R` | the same recipe in base R |
| `compare.csv` | published, generated and diff for every TP and TN cell |
| `checks.py` | the supporting observations above |
| `screen/` | the original screen's `run_meta.json` and `findings.v2.json` (one finding: TP) |
| `requirements.txt` | `numpy`, `scipy` |
| `sources/` | the workbook and the article XML (not committed) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This work was supported by the National Natural Science Foundation of China [grant numbers: 42271073 (H.S.), 42477329 (J.Z.) and 42311540015 (J.Z.)] and supported by the Southwest Minzu University Research Startup Funds[RQD2024012 (H.S.)] and Qinghai-Tibet Plateau unique grass germplasm resources and grassland ecological restoration innovation team project [2024CXTD11 (H.S.)]. The funders had no role in study design, data collection and interpretation, or the decision to submit the work for publication."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
