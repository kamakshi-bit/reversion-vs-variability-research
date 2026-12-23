## What each output is

- `outputs/tables/paper/`: Tables 1-4 and S1-S5 (CSV, .docx, LaTeX booktabs).
- `outputs/figures/`: F1 flow, F2 observed vs expected (A, B, C), F3 variance decomposition, F4 tipping point, F5 reverters vs null distributions, F6 baseline test agreement (UpSet-style). PDF and 300-dpi PNG.
- `outputs/tables/*.csv`: every intermediate table (full 3x3 excess matrices for every null, calibration, sensitivity, validation, tipping grid, HMM appendix).
- `outputs/tables/appendix_hmm.md`: the misclassification HMM appendix (documented negative result).
- `outputs/logs/decisions.md`: every analysis decision with date and reason. `outputs/logs/*.log`: config and sessionInfo per script.

## Key findings (numbers in the table below; keys in brackets)

- Under the primary nulls A and B, no primary HbA1c or FPG transition exceeds the noise-only expectation (`excess_primary_*`); no arm difference is significant after Holm (`armdiff_*`, p_holm = 1).
- Under Null C (secondary, added after calibration), HbA1c and FPG reversion and HbA1c 0-12m progression exceed published short-term variability (`excess_published_C_*`). The HbA1c result persists under Null C-LT with the long-term D-10 analytical CV at both QC levels (`excess_published_CLT_*`).
- Published short-term variability explains a small share of observed within-person HbA1c variance and about half for FPG (`share_within_var_published_*`).
- Tipping CVs (`tipping_*`): HbA1c 2.2-2.8x the current CV; FPG only 1.2-1.3x (fragile).
- Reverters' later risk (`reverter_*`): HbA1c lower risk of reverters is reproduced by Nulls A and B (explained by who reverts); FPG reverters' risk is higher than any null predicts. All groups have few events (low information).

## What failed or looked wrong

- Every null misses many calibration statistics (`calibration_outside_*`); Nulls A/B overpredict 12-month glucose diagnoses and the HbA1c 12-24m at-risk denominator (`validation_*`). "Below noise" results (FPG progression 12-24m) are flagged as possible null misfit and are not robust across 200 vs 1,000 simulations or sensitivity analyses.
- Null C does not reproduce between-visit correlations (by construction its wobble is short-term only); this gap is evidence of real within-person change, not a failure to fix.
- The 2hPG/FPG prediabetes overlap is over-predicted by every null (pilot, Stage 3).
- The misclassification HMM is not identifiable on K-DPP (`hmm_*`).
- The earlier exploratory FPG expectation (18.3%) could not be reproduced; it is superseded and not reported.
- The long-term D-10 CV source does not state its QC-level concentrations in the abstract; both levels were run.
- CVA figures come from other laboratories using the same methods, not the K-DPP laboratory.
