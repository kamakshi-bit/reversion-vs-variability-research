# Genuine versus apparent glycaemic stage transitions in type 2 diabetes

Kamakshi Pundir, Savita Gupta

Reproducible R code, aggregate results and final figures for the paper above.
Using the Kerala Diabetes Prevention Program (K-DPP), it asks which transitions
between normal glucose, prediabetes and diabetes exceed what within-person
measurement variability alone would produce, whether the lifestyle intervention
changes genuine transitions, and how well HbA1c, fasting plasma glucose (FPG)
and 2-hour OGTT glucose (2hPG) agree on stage. A secondary replication uses the
China Health and Retirement Longitudinal Study (CHARLS).

## What is in this repository

Code, settings and the package lockfile only. **No data and no results are
included.** Raw data (see "Data access") and every output (tables, figures,
intermediates) are produced by running the code; the output folders ship empty
(`.gitkeep`). `outputs/logs/decisions.md` is the analysis decisions log.

## Data access

| Dataset | Where | Licence |
|---|---|---|
| K-DPP trial data | https://doi.org/10.6084/m9.figshare.5661610 | CC BY 4.0 (open download) |
| CHARLS 2011 and 2015 | register at https://charls.charlsdata.com and request the 2011 and 2015 blood and survey files, plus Harmonized CHARLS (version D) | registration and data use agreement; **may not be redistributed** |

### Where to put the raw files

The code expects these exact paths, relative to the repository root. Do not rename or edit the files.

```
data/raw/kdpp/Primary outcome_K-DPP trial.xlsx
data/raw/kdpp/Secondary outcomes_K-DPP trial.xlsx

datasets/charls/raw/harmonized/H_CHARLS_D_Data.dta
datasets/charls/raw/2011/Blood_20140429.dta
datasets/charls/raw/2011/psu.dta
datasets/charls/raw/2015/Blood.dta
```

These four CHARLS files are the only ones the code reads. K-DPP alone runs the
main analysis; without the CHARLS files the `2x_charls` stage stops with a
missing-file error.

## How to run

Requires R 4.6.2. From the repository root:

```sh
Rscript -e 'renv::restore()'   # installs the locked package versions (renv.lock)
Rscript run_all.R              # every output from the raw data, then the unit tests
```

`Rscript tests/testthat.R` runs the unit tests alone. Figures are built afterwards
with Python 3 (`pandas`, `matplotlib`, `Pillow`, `python-pptx`):

```sh
python3 figures/make_figures.py   # reads the pipeline outputs; writes figures/final/
```

Expected runtime: a full run at `n_sims: 1000` takes a few hours on 6 cores
(`n_cores` in `config/analysis.yaml`).

All settings (cut-points, seeds, `n_sims`, `n_boot`, paths, null definitions,
sensitivity settings, cited variability values) are in `config/analysis.yaml`.
Every script logs the config and `sessionInfo()` to `outputs/logs/`. Every
number the paper quotes is written to `outputs/data/numbers.json` and
summarised in `outputs/manuscript_numbers.md`.

## Where the paper's results are produced

| Paper item | Produced at |
|---|---|
| Table 1, baseline by arm | `outputs/tables/paper/Table1_baseline.{csv,docx,tex}` |
| Table 2, primary outcomes | `outputs/tables/paper/Table2_primary_outcomes.{csv,docx,tex}` |
| Table 3, variance decomposition and tipping points | `outputs/tables/paper/Table3_variance_tipping*.{csv,docx,tex}` |
| Table 4, reverters | `outputs/tables/paper/Table4_reverters.{csv,docx,tex}` |
| Figs 1-4 | `figures/final/Fig1..Fig4` (`.pdf`, `.eps`, `.tif`, `_preview.png`); plotted values checked in `figures/figure_values_check.csv` |
| ESM tables, K-DPP | `outputs/tables/paper/TableS*` and supporting CSVs in `outputs/tables/` |
| ESM tables, CHARLS | `outputs/charls/tables/` |

Every number quoted in the text, with its source file and column, is written to
`outputs/manuscript_numbers.md`.

## Folder map

| Path | Contents |
|---|---|
| `config/analysis.yaml` | all settings |
| `R/` | general functions; take the standard long table (`id, cluster, arm, visit, test, value, on_med, stage, flags`) and know nothing about K-DPP |
| `R/staging.R` | cut-point staging (rounding before staging; medication rule) |
| `R/transitions.R` | 3x3 transition matrices, cumulative progression, attrition, reverters' later risk |
| `R/null_models.R` | mixed-model fits (nlme), between-test correlations, trial simulation, calibration of drift and selection spread, Null C |
| `R/excess.R` | observed vs expected, combined intervals, arm comparison |
| `R/bootstrap.R` | cluster bootstrap within arm |
| `R/calibration.R` | calibration statistics of a null |
| `R/sensitivity.R` | sensitivity variants (a)-(f) |
| `R/agreement.R` | kappa, prediabetes overlap, reverter agreement |
| `R/tables.R` | table helpers |
| `datasets/kdpp/` | K-DPP specific: `load.R` (columns, reshape), `eligibility.R` (flags, missing-by-design rule, dropout donors, trial design for simulation) |
| `analysis/01_load_stage.R` | load, stage, flags, check against the trial's own stage codes |
| `analysis/02_observed.R` | observed transitions, cumulative progression, attrition, agreement |
| `analysis/03_null_models.R` | fit nulls, calibrate, Null C parameters, pilot |
| `analysis/04_simulate.R` | `n_sims` simulated trials per null |
| `analysis/05_excess.R` | excess, arm comparison (Holm), null validation |
| `analysis/06_calibration.R` | calibration (Table S1), variance decomposition |
| `analysis/07_sensitivity.R` | sensitivity analyses (a), (a2), (b)-(f) |
| `analysis/08_tipping_point.R` | Null C tipping-point CVs |
| `analysis/09_reverters.R` | reverters' later-risk test |
| `analysis/91_ablation_oldspec.R` | diagnostic only, off by default, not reported |
| `datasets/charls/`, `analysis/2x_charls_*.R` | CHARLS replication (secondary): load and ID link, eligibility and missingness, two-wave Null C / C-LT with a mixture between-person level; outputs in `outputs/charls/` |
| `analysis/diagnostics/` | one-off diagnostics, not part of `run_all.R` (CHARLS FPG misfit; K-DPP baseline shape) |
| `tests/testthat/` | unit tests: staging traps, transition counting, excess, CHARLS link / units / fasting / staging, mixture |
| `outputs/` | all outputs, created by the pipeline: `tables/`, `charls/tables/`, `data/` (intermediates), `figures/`, `logs/`, `manuscript_numbers.md` |
| `outputs/logs/decisions.md` | analysis decisions log (shipped) |
| `figures/make_figures.py` | builds the manuscript figures into `figures/final/` (Python), after the pipeline has run |

## Staging

ADA cut-points: HbA1c < 5.7 / 5.7-6.4 / >= 6.5 %; FPG < 100 / 100-125 / >= 126 mg/dL;
2hPG < 140 / 140-199 / >= 200 mg/dL. HbA1c is stored as float32 (5.7 appears as
5.6999998) and is rounded to one decimal before staging. Glucose uses the mg/dL
columns. A person on diabetes medication at a visit is staged diabetic for every
test measured at that visit.

Check against the trial's own codes: HbA1c stages equal `hba1cada0/1/2`
exactly. `glycemiaADA0/1/2` combines FPG and 2hPG into NGT / IFG / IGT /
diabetes, so the two staged tests are combined the same way (diabetes if either
is diabetic; IGT if 2hPG is prediabetic; IFG if FPG is prediabetic and 2hPG is
normal; NGT if both are normal) and compared on values only. There are 0 mismatches
at every visit.

People diagnosed with diabetes by FPG or 2hPG at 12 months had no OGTT at 24 months.
Their 24-month 2hPG is flagged `missing_by_design` (n = 87) and kept apart from
`lost_to_followup`.

## The null models, in plain words

Every null simulates the whole trial: a screening population, IDRS selection
(59.1% pass), the baseline OGTT exclusion, the trial's 60 clusters, observed
loss to follow-up (resampled as whole-person patterns), and the missing-by-design
rule. Under every null nobody truly changes. Each person keeps a fixed personal
level, apart from drift shared by the whole population.

- **Null A (primary).** Each person fluctuates around a stable personal level
  plus population drift. The size of the fluctuation is estimated from the data
  with a linear mixed model (independent residuals). FPG and 2hPG are modelled
  on the log scale, and one scale factor corrects the between-person glucose spread
  for selection (calibrated to the trial's 16.7% baseline OGTT exclusion).
- **Null B (primary).** As A, with AR(1) residual correlation within person.
- **Null C (secondary, added after calibration).** Each person's true level is
  fixed apart from population drift, and the wobble equals published short-term
  test and biological variation (EFLM biological variation, analyser imprecision,
  NHANES III repeat OGTT; sources in `config/analysis.yaml` and the decisions log).
- **Uncorrected A and B (sensitivity).** Raw scale and no selection correction.

Excess = observed minus expected transitions. Excess over A or B would indicate
sustained individual change beyond the fluctuation seen in the data. Excess over
C means transitions beyond short-term wobble. Intervals pair each
cluster-bootstrap replicate of the observed data with a random simulated trial,
so they include both sources of uncertainty.

Primary outcomes are HbA1c and FPG reversion (prediabetes to normal) and
progression (prediabetes to diabetes), 0-12 and 12-24 months. Arm comparisons
are Holm-corrected within each null. 2hPG is exploratory.

## CHARLS replication (secondary)

A secondary replication in the China Health and Retirement Longitudinal Study
(CHARLS), 2011 to 2015, in people aged 45 or older. It asks whether fasting
glucose stage transitions exceed published short-term wobble (Null C and C-LT),
and how well HbA1c and FPG agree on stage. Scripts are `analysis/2x_charls_*.R`,
CHARLS code is in `datasets/charls/`, settings are in the `charls` block of the
config, and outputs go to `outputs/charls/`.

Data: see "Data access" above for the files and their paths.

What this replication does not do:

- CHARLS has two blood waves, no OGTT and no intervention, so Nulls A and B, the
  reverters' test and arm comparisons are not run.
- With two waves, within-person variance cannot separate temporary swings from
  lasting change.

FPG is the primary CHARLS test:

- It is used only when the person reported fasting, and only for values of
  40 mg/dL or more.
- People with diabetes by history (doctor diagnosis or diabetes medication,
  Harmonized CHARLS) are staged diabetic for a measured value, as in K-DPP.
- Drift is a wave fixed effect. It absorbs any constant lab shift plus ageing.

The labs changed between waves:

| | 2011 | 2015 |
|---|---|---|
| Lab | Capital Medical University | KingMed Diagnostics, Tianjin |
| Glucose method | enzymatic colorimetric | hexokinase |

A pre-specified check asks whether the between-wave FPG shift is constant on the
log scale. It regresses the 2015 log-glucose deciles on the 2011 deciles and
tests whether the slope is 1. **This check cannot separate lab change from
ageing. It only tests whether a constant shift is an adequate description.**
Tipping-point analyses vary the within-person CV and a linear recalibration of
the 2015 values.

Log FPG in CHARLS is far from normal: a peaked middle and a long right tail
(skewness about 2, kurtosis about 13). A normal model for the between-person level
misfits the 2011 distribution and the number of people at risk. So every CHARLS
null draws each person's stable level from a two-component normal mixture,
fitted to the 2011 values after removing that null's within-person variance
(deconvolution). A null is accepted only if the observed 2011 deciles and the
at-risk count fall inside its 95% simulation intervals. The normal-model results
are kept as a superseded supplementary table.

Result note: with the mixture, FPG reversion is "consistent" with wobble under C
and C-LT (the pre-specified branch of the quantile check). It becomes above if
2015 values are proportionally lower at higher concentrations (b < 0.95 under C,
b < 0.97 under C-LT); the quantile-check CI (0.915-1.052) does not exclude this. Within-person change is
heavy-tailed (kurtosis about 11), while the residuals stay normal; this is a
limitation.

HbA1c is reported as descriptives only, labelled "not analysable for
transitions: 2011 frozen-sample bias and lab change". The 2011 Blood Data Users'
Guide (p.11-12) warns:

> "it is possible that the values of HbA1c obtained from the samples that were
> frozen upon arrival in Beijing are lower than true values ... the average frozen
> HbA1c was lower than fresh samples after a year, and the relative error ratio
> between HbA1c from frozen samples and from fresh samples was significantly
> higher at high levels of fresh HbA1c (Liotta et al. 2013). So the use of a
> conventional high risk level for HbA1c in this data may not be appropriate."

## Decisions log

Every analysis decision, with its date and reason, is in
`outputs/logs/decisions.md`. That includes the primary null specification, the
correction to the missingness mechanism, the addition of Null C and its cited
values, and the superseded ablation.

## License

MIT (see `LICENSE`). The K-DPP data are CC BY 4.0 from their authors.
