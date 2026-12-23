# Analysis decisions log

## 2026-11-29 11:43 UTC — Primary null specification (before any Stage 4 excess results)

Decided by the PI after the Stage 3 pilot, before any excess or arm-comparison
result was computed.

- Primary null (Null A and Null B): FPG and 2hPG modelled on the natural-log
  scale (log-normal simulation); HbA1c on its original scale.
- One scale factor multiplies the between-person SD of both log-glucose tests in
  the simulated screening population, calibrated so the simulated share excluded
  at the baseline OGTT matches the trial's 16.7% (202/1,209). This is the only
  calibration target.
- Validation only (not used for calibration): baseline HbA1c >= 6.5 count (~52),
  kappa per test pair and baseline prediabetes overlap counts, IDRS pass share.
- Sensitivity: "uncorrected" Null A and B (raw scale, no scale factor).
  Both specifications go through Stage 4 and Stage 5.
- Acceptance rule: proceed if the exclusion share is about 16.7% and the
  HbA1c >= 6.5 check stays near 52. If 2hPG still over-agrees, accept and flag
  (2hPG is exploratory); no further adjustments.

## Earlier decisions (Stage 1)
- Medication override applies only to tests measured at that visit.
- "Not known" medication treated as not on medication (counts in medication_not_known.csv).
- Missing 24m 2hPG split into missing_by_design (n=87) and lost_to_followup.
- Medicated person-visits excluded from mixed-model fits.
- Only the 87 referred (12m glucose diagnosis) have exits from diabetes flagged as treatment-affected.

## 2026-11-29 11:53 UTC — Pilot accepted
Accepted under the pre-stated rule: simulated OGTT exclusion share ~16.7% in both
primary nulls (A 17.0%, B 16.3%); observed baseline HbA1c >= 6.5 count (52) inside
both simulated intervals (A mean 48.7, B mean 44.6). The 2hPG/FPG prediabetes
overlap misfit (all-three and FPG&2hPG over-predicted, FPG-only under-predicted)
is flagged and will be reported in Stage 5 calibration. No further adjustment.

## 2026-11-29 11:53 UTC — Correction to the simulated missingness mechanism
Not an outcome calibration. Loss to follow-up is now resampled as whole-person
patterns (all tests x all follow-up visits together) from observed donors within
strata of arm x baseline FPG stage, replacing per-test resampling, so that
within-visit missingness across tests is preserved. For donors in the
missing-by-design group, the unobservable 24m 2hPG loss indicator is set equal
to their 24m FPG loss indicator (whole-visit loss). The missing-by-design rule is
applied after dropout, exactly as before.

## 2026-11-29 12:31 UTC — Checkpoint 4 review
- FPG benchmark miss (expected 0->12 reversion 16.4% primary A vs earlier 18.3%)
  accepted, pending a diagnostic ablation.
- Ablation (diagnostic only, not reported): "old-spec" null = raw scale,
  uncorrected spread, fitted visit effects used directly as drift, no re-simulated
  selection, per-test missingness (analysis/91_ablation_oldspec.R,
  config ablation_oldspec). Result: FPG 20.6% (A) / 19.1% (B); HbA1c 39.7% / 38.7%.
  It does NOT land near 18.3%, so the explanation is NOT confirmed; the earlier
  script is not available for a direct comparison.
- Extra validation added (reported, not calibrated): simulated 12m glucose
  diagnoses vs observed 87, and 12->24 at-risk denominators per primary transition.
  Primary nulls overpredict 12m diagnoses (~110 vs 87), so "below noise"
  progression cells are flagged as possible null misfit.
- Excess interval changed: each cluster-bootstrap replicate of the observed data is
  paired with a randomly drawn simulated trial; percentiles of observed_b - expected_s
  form the single interval used for every above / consistent / below classification,
  all tables, all nulls. The arm difference uses the same pairs.
- Wording: the null is fluctuation around a stable personal level plus population
  drift; excess indicates sustained individual change. "Below noise" is not described
  as a real effect unless validation shows the null is well calibrated for it.
- Sensitivity (f) IPAW added: weights from logistic models on arm, baseline stage,
  age, sex, BMI; held fixed across bootstrap replicates.
- Sensitivity (a) interpreted literally: only 2hPG values < 54 mg/dL are removed
  (it cannot change HbA1c or FPG results).

## 2026-11-29 12:40 UTC — Stage 6a
- Primary Nulls A and B frozen; no further tuning.
- Ablation stopped. The earlier 18.3% FPG expectation came from an unrecoverable
  exploratory script; it is superseded and will not be reported.
- Null C "published short-term variability" added (built on primary A: log glucose,
  visit drift, random intercept per person within cluster, same selection
  re-simulation, whole-person missingness, missing-by-design). Within-person residual
  SD fixed; AR(1) not used; cross-test correlations kept from Null A; between-person
  variance = observed baseline variance (model scale) - cluster variance - fixed
  within variance; then the same single selection scale factor on log-glucose
  between-person SD calibrated to the 16.7% OGTT exclusion share.
  Meaning: each person's true level is fixed apart from population drift, and
  wobble equals published short-term test and biological variation. Excess under C
  = transitions beyond short-term wobble.
  Values (all verified from the source abstract or full text via Europe PMC):
  | Test | Quantity | Value | Source | DOI | Population |
  |---|---|---|---|---|---|
  | HbA1c | CVI | 1.2% (0.3-2.5) | Aarsand et al., EFLM BV meta-analysis, Adv Lab Med 2020 | 10.1515/almed-2020-0029 | healthy adults, BIVAC-compliant studies |
  | HbA1c | CVA | 1.16% (between-run, 4.7% HbA1c) | Evaluation of Bio-Rad D10 for HbA1c, Ann Biol Clin 2008 | 10.1684/abc.2008.0194 | analyser evaluation (same analyser as K-DPP) |
  | FPG | CVI | 5.0% (4.1-12.0) | Aarsand et al., EFLM BV meta-analysis, Adv Lab Med 2020 | 10.1515/almed-2020-0029 | healthy adults |
  | FPG | CVA | 1.82% (day-to-day SD 0.08 mmol/L at 4.4 mmol/L, Roche cobas c501 GLUC3) | van den Berg et al., Sci Rep 2015 | 10.1038/srep08875 | hospital laboratory evaluation (same platform family as K-DPP COBAS 6000) |
  | 2hPG | total within-person CV | 16.7% (15.0-18.3), ~2-week repeat OGTT | Selvin et al., Arch Intern Med 2007 | 10.1001/archinte.167.14.1545 | 685 NHANES III adults without diagnosed diabetes |
  Total CV: HbA1c sqrt(1.2^2+1.16^2)=1.67%; FPG sqrt(5.0^2+1.82^2)=5.32%; 2hPG 16.7%
  (Selvin's CVw already includes analytical variation, so no CVA is added).
  Log-scale SD = sqrt(log(1+CV^2)) for FPG and 2hPG; HbA1c is on the raw scale
  (as in Null A), SD = 1.67% x observed baseline mean HbA1c.
  Caveat: CVI is from healthy adults over weeks; K-DPP intervals are 12 months.
- Sensitivity (a2) added: drop the whole OGTT person-visit (FPG and 2hPG) when 2hPG
  < 54 mg/dL. (a) kept.
- IPW (f): attrition weight model re-estimated inside each bootstrap replicate.
- (d) FPG + HbA1c combined 0->24: secondary analysis, no Holm adjustment.

## 2026-11-29 13:00 UTC — Stage 6b
- K-DPP lab methods verified (main outcome paper, Thankappan et al., PLoS Med 2018,
  doi:10.1371/journal.pmed.1002575, full text via Europe PMC PMC5991386):
  "HbA1c was measured using the high-performance liquid chromatography method on a
  D-10 BIORAD analyzer and lipids by enzymatic methods on a COBAS 6000 analyzer, using
  kits supplied by Roche Diagnostics, Switzerland." and "Plasma glucose was measured
  using the hexokinase method on a COBAS 6000 analyzer, with kits supplied from Roche
  Diagnostics, Switzerland." Laboratory: "a nationally accredited laboratory"; the
  protocol (Sathish et al., BMC Public Health 2013, doi:10.1186/1471-2458-13-1035)
  says "a laboratory accredited by the National Accreditation Board for Laboratories
  (NABL)" (laboratory not named). Methods match the CVA sources (Bio-Rad D-10; Roche
  hexokinase GLUC3 on cobas c501, the clinical-chemistry module of COBAS 6000).
  CVA values unchanged; the CVA figures are from other laboratories using the same
  methods, not from the K-DPP laboratory.
- Null C status: SECONDARY ANALYSIS, ADDED AFTER THE CALIBRATION CHECKS OF STAGE 5.
  Reason: Stage 5 showed Nulls A and B miss many calibration statistics (glucose
  between-visit correlations lower than simulated), and A/B estimate within-person
  variability from the same data, so they cannot separate short-term wobble from
  sustained individual change. Null C fixes the wobble at published short-term
  variability to make that separation. Labelled "secondary (added after calibration)"
  in every table; Holm applied within each null.
- Tipping-point analysis for Null C (n_sims = 200) and reverters' later-risk test
  (secondary, added) introduced.
- Comparators for the tipping-point CVs (cited): HbA1c within-subject CV median 8.3%
  (IQR 6-10%) in type 2 diabetes, 1.7% in healthy subjects (systematic review, PLOS ONE
  2023, doi:10.1371/journal.pone.0289085); long-term (8-month, single lot) analytical
  CV of Bio-Rad D-10 HbA1c 3.04% (QC level 1) and 1.34% (level 2) (Lab Med 2026,
  doi:10.1093/labmed/lmag052). No citable within-person CV of fasting glucose in
  prediabetes/diabetes and no long-term analytical CV for Roche hexokinase glucose on
  COBAS 6000 were found.

## 2026-11-29 14:26 UTC — Stage 7
- Null C-LT (sensitivity of C, secondary): HbA1c total CV = sqrt(CVI^2 + long-term CVA^2) with
  the 8-month single-lot Bio-Rad D-10 internal-QC CV (Lab Med 2026, doi:10.1093/labmed/lmag052).
  The abstract gives 3.04% (level 1) and 1.34% (level 2) without QC concentrations; the full
  text is not open access, so both were run (total CV 3.27% and 1.80%). FPG keeps the
  short-term CVA: no citable long-term figure was found. n_sims = 1,000.
- Tipping-point comparators: the PLOS ONE 2023 8.3% figure is a reference row only, labelled
  "visit-to-visit variability in type 2 diabetes, includes real change; not a measure of
  short-term wobble". Main comparator: the C-LT total CVs.
- Reverters' test: risk difference added (cluster-bootstrap CI, simulated distributions under
  A, B, C, C-LT); groups with fewer than 5 events marked low-information; by-arm moved to the
  supplement (Table S4).
- Table S5 (200 vs 1,000) is computed within one run from the first 200 simulations (identical
  to a 200-simulation run because seeds are per simulation).
- HMM appendix enabled (run_hmm_appendix: true), fitted once with msm defaults, not tuned.
- The old 18.3% ablation is not reported.

# CHARLS

## 2026-11-30 — Stage C, steps 0-1 (stopped at step 1)

**Files.** Under `datasets/charls/raw/`:
- 2011: Blood_20140429, biomarkers, demographic_background, health_status_and_functioning, psu, weight, plus the other wave-1 modules.
- 2015: Blood, Biomarker, Demographic_Background, Health_Status_and_Functioning, Weights, Sample_Infor, plus the other wave-3 modules.
- Harmonized: H_CHARLS_D_Data.dta.

The documentation (blood_user_guide_en_20140429.pdf, CHARLS_codebook.pdf, CHARLS_2015_Blood_Data_Release_Note.pdf, CHARLS_2015_Codebook.pdf, Harmonized_CHARLS_D.pdf, H_CHARLS_D_do_file.do) was moved unchanged to `datasets/charls/docs/`. `datasets/charls/raw/` was added to `.gitignore`.

**2011 lab and methods** (2011-2012 National Baseline Blood Data Users' Guide, 2014; page numbers are the guide's printed page numbers):
- p.6: assays "were performed at the Youanmen Center for Clinical Laboratory of Capital Medical University".
- p.6, Table 1, HbA1c: "Boronate affinity HPLC", CV within-assay 1.90%, between-assay 2.10%, range 0-40%.
- p.6, Table 1, glucose: "Enzymatic colormetric test", CV within-assay 0.90%, between-assay 1.80%, range 2-450 mg/dL.
- p.4, sample types: glucose was measured on plasma ("a 4 mL tube of whole blood was collected to obtain plasma ... stored frozen at −20 °C ... stored at −80 °C until assay"); HbA1c on whole blood ("one 2 mL tube was collected for the HbA1c assay ... placed at −80 °C").
- p.7: the samples were assayed February to June 2013.
- p.14, Table 5: glucose is reported in mg/dL. HbA1c is in %, per the p.6 range "0 - 40%".

**2011 fasting.** p.3: "We asked respondents to have fasted overnight, but we took blood even if they were not fasting and we noted their status, which is a variable in the data. Over 92% of respondents who gave blood reported that they were fasting." The guide gives no further definition (e.g. a number of hours).

**2011 weights.** p.8-9: `bloodweight` corrects for "household and individual non-response as well as non-participation in the blood collection". It is built from the individual weight times the inverse of the predicted probability of giving blood, capped at the 99th percentile. The guide says it relies on "a selection on observables assumption ... which is strong".

**2011 stated data problem.** p.11-12: "it is possible that the values of HbA1c obtained from the samples that were frozen upon arrival in Beijing are lower than true values ... the average frozen HbA1c was lower than fresh samples after a year, and the relative error ratio between HbA1c from frozen samples and from fresh samples was significantly higher at high levels of fresh HbA1c (Liotta et al. 2013). So the use of a conventional high risk level for HbA1c in this data may not be appropriate." This is a documented bias that depends on concentration, together with a warning against conventional HbA1c cut-points.

**2015** (Blood Data Release Note, version 20190620; page numbers are the printed numbers):
- p.4, Table 1, units: `bl_glu` "Glucose, mg/dl"; `bl_hbalc` "Glycated Hemoglobin, %"; `bl_fasting` "Fasting Blood Sample or not".
- p.2, weights: "only release cross-sectional weights ... panel weights depend on analysis purpose. Users can construct panel weights". `Blood_weight` was "constructed in the same way as that in wave 1".
- p.1, ID: "You need to adjust the householdID and ID in the baseline, as noted in the release note of 2013 wave."
- p.3: for the lab, methods and sample type it refers to Chen et al. (2019), "Venous Blood-based Biomarkers in CHARLS ... 2015 Wave", American Journal of Epidemiology. That paper is not among the local files.
- The 2015 codebook (PDF p.1185-1187) gives only labels and summaries. `bl_fasting` is coded 1 Yes (11,364) / 2 No (2,055).

**Stopped.**
1. The 2015 lab, HbA1c method and analyser, glucose method and sample type are not in any local document. The source is Chen X et al., Am J Epidemiol 2019, which is also needed for the CVA in step 5.
2. The 2011 guide documents a concentration-dependent bias from freezing HbA1c and says conventional HbA1c cut-points "may not be appropriate". The spec says to stop if a guide states a specific problem of this kind.
3. The 2013 release note, which gives the baseline ID adjustment, is not in the local files.

No data were read and no analysis was run.

## 2026-11-30 — Stage C decisions received; steps 1-3 (stopped at step 3)

**User decisions.**
- FPG is the primary CHARLS test. HbA1c is exploratory only ("exploratory (frozen-sample bias, 2011)"), and Holm adjustment applies only within the FPG cells.
- The link uses the Harmonized CHARLS IDs.
- haven is approved.
- Fasting is self-reported.
- `datasets/charls/docs/` stays untracked and is now in `.gitignore`.

**Chen et al. 2019.** Chen X, Crimmins E, Hu PP, et al. Am J Epidemiol 2019;188(11):1871-1877, doi:10.1093/aje/kwz170, PMID 31364691, PMC6825825.
- The full text could not be reached. Europe PMC fullTextXML returned HTTP 500. NCBI efetch says "The publisher of this article does not allow downloading of the full text in XML form". The PMC web page returned a reCAPTCHA challenge.
- The abstract states only: "In the 2015 wave of CHARLS, 13,013 respondents located in 150 counties around China donated whole blood, which was assayed on a range of indicators." (Abstract; no page number.)
- 2015 lab: not available. HbA1c method: not available. Glucose method: not available. Sample type: "whole blood" donated (abstract); the assayed fraction is not available. Fasting procedure: not available. Lab CV: not available.

**HbA1c frozen-sample warning** (2011 Blood Data Users' Guide, p.11-12; quoted in full in the section above and in the README).

**Fasting definition.** Self-reported fasting status: 2011 `qc1_va003`, 2015 `bl_fasting` = 1. No hours-based definition exists in either guide.
- 2011 `qc1_va003` has no value labels in the file: 1 = 10,627, 2 = 963, missing 257.
- I take 1 to mean "fasting". The share coded 1 among non-missing values is 91.7%, against the guide's "Over 92%" (p.3). The 2015 coding (1 Yes, 2 No) is the same.
- This interpretation rests on that consistency only. It is not documented for the 2011 variable.

**ID link** (Harmonized CHARLS D codebook, printed p.24: "ID_w1 is an 11-digit character identifier for each Wave 1 respondent ... ID consists of ... HouseholdID, which is a 10-digit ... and PNC, which is a 2-digit character person identifier ... the 10th digit is an indicator for splitting household due to divorce").
- The 11→12-digit rule (first 9 digits + "0" + last 2 digits) agrees with the Harmonized ID for 17,708 of 17,708 wave-1 respondents (100%).
- Every 2011 blood ID (11,847 of 11,847) is in Harmonized `ID_w1`. Every 2015 blood ID (13,420 of 13,420) is in Harmonized `ID`.
- 7,648 people with 2011 blood also have 2015 blood. The rule and the Harmonized link give the same 7,648.

**Diabetes by history** (Harmonized CHARLS D, printed p.127: RwDIABE indicates "whether or not a doctor has told the respondent they had a specific condition ... whether the respondent reported having diabetes or high blood sugar"; printed p.145-146: RwRXDIAB_C "r takes any meds for diabetes"). Planned rule: history = RwDIABE = 1 or RwRXDIAB_C = 1. Special missing codes count as no history, following the K-DPP "not known" rule. Not yet applied.

**Deaths.** Of the 11,847 people with 2011 blood, `r3iwstat` is: 1 respondent 10,385; 4 non-response, alive 402; 5 died this wave 353; 6 died before wave 2 198; 9 alive/dead unknown 509. Codes are from the Harmonized codebook, printed p.30.

**Descriptives (step 3), STOPPED.**

| Value | n | mean | SD | p1 | p25 | median | p75 | p99 |
|---|---|---|---|---|---|---|---|---|
| HbA1c 2011 (%), all | 11,706 | 5.26 | 0.82 | 4.10 | 4.90 | 5.10 | 5.40 | 9.10 |
| HbA1c 2015 (%), all | 13,409 | 5.97 | 0.99 | 4.70 | 5.50 | 5.80 | 6.10 | 10.60 |
| HbA1c 2011, both waves | 7,648 linked | 5.26 | 0.81 | 4.10 | 4.90 | 5.10 | 5.40 | 8.91 |
| HbA1c 2015, both waves | 7,648 linked | 6.01 | 1.01 | 4.80 | 5.50 | 5.80 | 6.20 | 10.90 |
| FPG 2011 (mg/dL), fasting | | 109.86 | 35.14 | 73.08 | 94.50 | 102.24 | 112.68 | 269.16 |
| FPG 2015 (mg/dL), fasting | | 100.46 | 30.39 | 63.75 | 87.84 | 93.69 | 102.70 | 252.25 |
| FPG 2011, fasting at both waves | | 109.61 | 33.76 | 74.16 | 94.68 | 102.24 | 112.14 | 265.68 |
| FPG 2015, fasting at both waves | | 101.30 | 31.75 | 63.06 | 88.29 | 95.50 | 104.50 | 268.47 |

These are unweighted, before the age and history rules.

Between-wave mean shift in people with both waves: HbA1c +0.75 percentage points; FPG −8.3 mg/dL.

Simple before/after stage counts, values only (no medication rule, no age filter):
- HbA1c: 3,494 of 6,528 (53.5%) baseline normal → prediabetes. That is above the 15 percentage-point stop threshold.
- FPG (fasting at both waves): 280 of 2,322 (12.1%) normal → prediabetes, under the threshold. But the shift is downward, and 1,713 of 2,738 (62.6%) baseline prediabetes → normal.

Possibly implausible values (not removed):
- glucose < 40 mg/dL: 2011 n = 18 (minimum 18.0), 2015 n = 0;
- glucose > 500: 12 and 8;
- HbA1c < 4.0%: 54 and 6;
- HbA1c > 15%: 0 and 5.

Units are the same in both waves (mg/dL; %), per the documentation.

Stopped under the step 3 rule. No analysis file was written and nothing was simulated.

## 2026-11-30 — Stage C, step-3 decisions; documentation check; pre-specified rules (logged before any CHARLS analysis was run)

**Chen et al. 2019** (Am J Epidemiol 188(11):1871-1877, local copy `datasets/charls/docs/kwz170.pdf`). Each of the user's items, checked against the PDF:
- **Lab — confirmed.** p.1873: "Transportation was provided by KingMed Diagnostics, located in Tianjin, a city neighboring Beijing." The Table 1 title (p.1874) reads "Methods and Technical Parameters of Bioassays at KingMed Diagnostics Laboratory, Tianjin, China".
- **HbA1c — confirmed.** Table 1 (p.1874): "HbA1C, % — High performance liquid chromatography — <1.16 — <1.27 — 3.85–17.80" (within-assay CV, between-assay CV, detection limit).
  - p.1873: "one 2-mL tube was collected for the HbA1C assay. This 2-mL tube of whole blood was stored at 4°C in local hospitals until the tubes were picked by the cold-chain shipping company ... shipped with dry ice ... These specimens were placed in −80°C freezers ... These specimens remained in the −80°C deep freezer, until they were shipped to KingMed via cold chain and assayed the following day."
  - "Frozen at −80 °C before assay" is correct. Before freezing, the samples were held at 4 °C locally and shipped on dry ice.
- **Glucose — confirmed.** Table 1: "Glucose, mmol/L — Hexokinase — <0.40 — <2.50 — 0.13–39.58". The table gives mmol/L; the released variable `bl_glu` is in mg/dL (release note p.4).
  - p.1873: "Three tubes of venous blood were collected from each respondent using a standard protocol and ethylenediaminetetraacetic acid–K2 anticoagulant vacuum tubes ... a 6-mL tube of whole blood was collected to obtain plasma." So the tube is EDTA-K2.
- **Cumulative interassay CV — confirmed, with a wording nuance.** p.1873: "Cumulative interassay coefficients of variation were 2%–3% for HbA1C, lipid panel, blood urea nitrogen, creatinine, and uric acid. Interassay coefficients of variation were approximately 5% for cystatin C, hsCRP, and glucose."
  - Nuance: the glucose sentence says "Interassay", not "Cumulative interassay". I read it as continuing the same cumulative QC summary.
- **Fasting — page numbers corrected.**
  - "Respondents were asked to fast overnight and come to the blood collection location in the morning" is on p.1872, not p.1873.
  - "Most respondents fasted (85%), but blood was collected even if they had not fasted, and we noted their status" is on p.1873.
  - "Approximately 85% of respondents who gave blood reported that they were fasting" is on p.1874, not p.1875.
  - p.1875 has "the 10,983 respondents who reported fasting overnight".
- **Weights — confirmed.** p.1873: "A sample weight for the wave 3 blood data was generated, to correct for nonparticipation, by multiplying the wave 3 individual sample weight by the propensity score (predicted probability) that someone who was in wave 3, and was eligible to give blood, did provide a blood sample."
- **Other handling, 2015.**
  - p.1874: "The median time from collection to centrifuge was 78 minutes (mean = 79 minutes; 95th percentile: 140 minutes; 99th percentile: 174 minutes)."
  - p.1873: "The venous blood was kept under 4°C until the specimens were centrifuged"; "Blood samples were sent to the local laboratory within 2 hours of collection, using protocols that varied by tube."
- **About wave 1** (Chen p.1872): "Due to fieldwork difficulties, blood collection lagged behind the survey by half a year on average, and the temperature for some batches of blood rose above freezing during shipment from study sites to the central storage location."
- **Harmonization** (Chen p.1872): "Four of the blood-based markers—total cholesterol, high-density lipoprotein (HDL) cholesterol, high-sensitivity C-reactive protein (hsCRP), and glycated hemoglobin (HbA1C)—are being harmonized with the other HRS studies by comparing assays done across labs and adjusting for the effects of collection, handling, and freezing protocols."

**2011 tube type and handling** (2011 blood guide, printed p.4).
- The tube type for plasma glucose (fluoride or EDTA) is **not stated**: "a 4 mL tube of whole blood was collected to obtain plasma". No anticoagulant is named anywhere in the guide or in the 2011 codebook.
- Time to centrifuge is not stated directly: "The venous blood was processed and divided into these two components within the same timeframe as the CBC measurement". The CBC was measured "within 141 minutes" for 75% of fasting samples collected centrally, median 97 minutes. Samples were transported at 4 °C, plasma was stored at −20 °C, then shipped to Beijing within 2 weeks and kept at −80 °C. Assays ran February–June 2013 (p.7).

**Do the waves differ?**
- Lab: CMU Youanmen 2011 vs KingMed Tianjin 2015.
- Glucose method: enzymatic colorimetric vs hexokinase.
- Tube: not stated in 2011 vs EDTA-K2 in 2015. Whether the tube type differs therefore cannot be determined.
- Time to centrifuge: not stated in 2011 (same timeframe as the CBC, median 97 minutes) vs median 78 minutes in 2015.
- Timing: a half-year lag from survey to blood draw, plus some 2011 shipments above freezing (Chen p.1872), vs simultaneous collection with monitored cold chain in 2015.
- The size of any glycolysis effect is not estimated.

**Harmonized HbA1c search** (local files only).
- `H_CHARLS_D_Data.dta`: 3,399 variables. None contain "a1c", "hba", "glu" or "glycat". The only blood-related variables are biomarker weights (`r*wtrespbio*`) and `r*bldpos`.
- `Harmonized_CHARLS_D.pdf` text and `H_CHARLS_D_do_file.do`: 0 hits for HbA1c, glycated or glycosylated.
- No adjusted or harmonized HbA1c exists locally.

**User decisions recorded.**
- HbA1c: descriptives only, labelled "not analysable for transitions: 2011 frozen-sample bias and lab change". No nulls and no tipping analysis.
- Fasting glucose < 40 mg/dL at a wave is excluded (that wave's value set missing). Sensitivity: < 54 mg/dL. Values > 500 are kept.
- Wobble values for FPG: CVI 5.0% (EFLM, as K-DPP).
  - Null C: CVA 1.80% in 2011 (2011 guide p.6, between-assay) and 2.50% in 2015 (Chen Table 1, between-assay).
  - Null C-LT: CVA 1.80% in 2011 and 5% in 2015 (Chen p.1873).
  - CVA is applied per wave: the simulation residual SD differs by wave.

**Pre-specified FPG quantile check** (logged before running).
- Sample: age ≥ 45 in 2011; fasting at both waves (2011 `qc1_va003` = 1, 2015 `bl_fasting` = 1); glucose ≥ 40 mg/dL at both; no diabetes history in 2011 (`r1diabe` = 1 or `r1rxdiab_c` = 1).
- Statistic: on log glucose, the 10th–90th percentiles (9 deciles) at each wave; slope b from an OLS regression of the 2015 deciles on the 2011 deciles.
- 95% CI: percentile bootstrap over communities (PSU), n_boot = 1,000. Seed = config seed.
- Rule:
  - If the CI includes 1, the shift is treated as constant on the log scale and the wave effect absorbs it; tipping analysis 6(b) is a sensitivity analysis.
  - If the CI excludes 1, an FPG cell counts as "above" or "below" only if it keeps that classification with the 6(b) recalibration at both ends of the CI for b. Otherwise it is "not determinable".
- This check cannot separate lab change from ageing. It only tests whether a constant shift on the log scale describes the data adequately.

**Analysis decisions taken now** (before running; flagged for review).
- PSU = community (`communityID`, 450 units; `psu.dta` is keyed by community). The cluster bootstrap resamples communities. The mixed model nests person within community.
- Diabetes history at a wave = Harmonized `rWdiabe` = 1 or `rWrxdiab_c` = 1. Special missing codes count as "no history", following the K-DPP "not known" rule. A person with history at a wave is staged diabetes for FPG at that wave only if a valid fasting FPG exists.
- 2011 fasting: 1 = fasting is accepted only if the fasting-code check passes (glucose higher in the non-fasting group at both waves).
- Simulation population: eligible people without diabetes history in 2011, by community, in their observed numbers.
  - Missing 2015 FPG (death, non-response, no blood, not fasting, < 40) is resampled as whole-person patterns within the baseline FPG stage.
  - The < 40 rule is applied to simulated values too.
- Holm: excess p-values (two-sided, from the paired bootstrap–simulation draws) are Holm-adjusted within each null across the 2 FPG primary cells (reversion and progression, 2011→2015). Classification uses the combined 95% interval, as in K-DPP.
- (w) uses the 2011 cross-sectional `bloodweight` as a person weight on observed transitions. No panel blood weight exists: the 2015 note says "users can construct panel weights".
- (i) IPAW model: P(valid 2015 FPG) ~ baseline FPG stage + age + sex + urban (`psu.dta` `urban_nbs`), refit in every bootstrap replicate.
- (e) excludes people with diabetes history in 2011. People with history in 2011 are staged diabetes in 2011, so they are not in the prediabetes rows. (e) is therefore expected to equal the primary analysis for reversion and progression; it is reported anyway.
- (n) excludes values within ±3 mg/dL of a cut-point, as K-DPP (c).
- Tipping (a): raise CVI (common to both waves) on a 0.5-point grid, CVA per wave fixed, until the cell stops being "above", up to the within-person SD of a fitted two-wave Null A. Reported as total CV per wave beside the C and C-LT totals.
- Tipping (b): y' = m + b·(y − m) on observed 2015 FPG, where m is the mean of valid 2015 FPG values. b = 0.90–1.10 in steps of 0.01. The null is re-calibrated to the recalibrated means. 200 simulations per point, as in K-DPP tipping.

## 2026-11-30 — CHARLS FPG misfit: diagnostics, decision and pre-specified mixture rule (logged before running)

**Quote-list corrections accepted** (see the Chen et al. entry above):
- "Asked to fast overnight" is on p.1872.
- "About 85% fasted" is on p.1873 and p.1874.
- The 5% glucose CV sentence reads "Interassay", not "Cumulative interassay".

**Diagnostics** (`analysis/diagnostics/charls_fpg_diagnostics.R`, outputs `outputs/charls/tables/diag_*.csv`).
- A two-wave Null A, which uses the data's own within-person SD (0.137 on the log scale), still leaves reversion above: +6.7 [+3.4, +10.0]. Progression is also above: +2.0 [+0.4, +3.6].
- The SD of log FPG is equal at the two waves (0.186 in 2011, 0.183 in 2015).
- The shape is far from normal: skewness 2.1 and kurtosis 13.9 in 2011; skewness 1.9 and kurtosis 12.8 in 2015; within-person change has kurtosis 10.9. Every null gives normal shapes.
- Observed 2011 deciles are much narrower in the middle: p10–p90 is 4.48–4.83 observed against 4.41–4.88 simulated. Observed prediabetics sit closer to 100 mg/dL. All nulls predict too few at risk: about 2,350 against 2,555.
- Regression toward the mean by decile matches Null A except at the top decile (−0.29 observed vs −0.25).
- Removing 2011 values < 54 or 18 outlying communities has no effect.
- Cause classified as (ii), non-normal shape.

**User decision: option (B) for every CHARLS null** (C, C-LT and the two-wave diagnostic A). Pre-specified rule:
1. The between-person level of log FPG is a two-component normal mixture. It is fitted by deconvolution to the 2011 log FPG values of the sample used to fit the nulls: eligible, no 2011 diabetes history, valid fasting FPG.
   - Model: observed = level + e, with e ~ N(0, s_w²), where s_w is that null's 2011 within-person SD (published for C and C-LT, fitted for A).
   - Fitted by EM with each component's variance at least s_w². The level components are then N(m_k, σ_k² − s_w²).
   - Fixed at 2 components. A 3-component fit and the BIC of both are reported as a check only.
2. Implementation (added now, before running). The simulation keeps its cluster + person normal structure. Each person's total level is mapped to the mixture by its normal score (Gaussian copula): level' = Q_mix(Φ(level / SD_level)), with Q_mix centred so its mean is 0 (drift stays in the wave effect).
   - This keeps the community correlation and the ranks, and gives the mixture as the marginal distribution.
   - The mixture is fitted once, to the primary null-fitting sample. Sensitivity variants reuse the same simulated cohorts.
3. Within-person SD unchanged; residuals stay normal; wave effect (drift) re-calibrated as before.
4. Acceptance rule, applied per null: the observed 2011 deciles of log FPG and the observed at-risk count (2,555 prediabetic at 2011 with a 2015 value) must fall inside the 95% simulation intervals.
   - If either fails, that null is reported as misfitting. No further tuning.
5. Limitation, logged: within-person change is heavy-tailed (kurtosis 10.9). The residuals stay normal, as the published CVs assume.
6. The normal-model results are kept as a supplementary table, labelled "superseded: normal between-person distribution, misfit".

**K-DPP shape check** (user rule).
- If any test has |skewness| > 1, or its baseline deciles fall outside the simulation intervals under A, B or C, the same mixture is run for that test in K-DPP as a sensitivity analysis only (Nulls A, B, C, C-LT).
- Otherwise nothing is changed.
- Baseline skewness and kurtosis in the analysis sample (model scale), computed before this entry:

  | Test | Skewness | Kurtosis |
  |---|---|---|
  | HbA1c | 0.27 | 3.52 |
  | log FPG | −0.10 | 2.86 |
  | log 2hPG | −0.53 | 3.86 |

- The decile check is pending.

## 2026-11-30 — CHARLS mixture result; K-DPP baseline decile check

**Acceptance rule** (`outputs/charls/tables/acceptance_rule.csv`).
- Mixture Null C: accepted (0 of 10 checks outside).
- Mixture Null C-LT: accepted (0 of 10).
- Mixture diagnostic A: misfitting (6 of 10 outside). Its fitted within-person SD (0.137) is larger than the SD of the observed peaked core (0.107), so the core level component collapses to the variance floor.
- All three normal nulls: misfitting (8–9 of 10 outside).
- The observed deciles were computed on values rounded to whole mg/dL, as simulated values are. This was decided before looking at the checks, so rounding cannot fail them.

**Primary table** (`outputs/charls/tables/primary_outcomes.csv`).

| Null | Reversion | Progression |
|---|---|---|
| Mixture C | consistent, +1.0 [−2.1, +4.3] | above, +8.2 [+7.1, +9.4] |
| Mixture C-LT | consistent | above |
| Mixture diagnostic A (misfitting) | below | above |

The normal-model table is in `primary_outcomes_superseded_normal.csv`.

**K-DPP decile check** (`analysis/diagnostics/kdpp_shape_check.R`; outputs `outputs/tables/diag_kdpp_baseline_*.csv`; 200 simulations per null, same seeds as script 04).
- Every |skewness| is ≤ 1.
- HbA1c: p50 and p60 sit on the lower bound of the interval. This is an artifact of comparing float32 values with rounded ones: 5.6999998 against 5.7. After rounding to 0.1, they are inside.
- FPG: deciles outside under A, B and C (p10 and p60–p90). The simulated baseline is too wide.
- 2hPG: 7 of 9 deciles outside.
- So the user's trigger applies to FPG and 2hPG.
- **Not run; needs a decision.** In K-DPP the baseline sample is selected (IDRS, then the OGTT exclusion), while the simulated level is the screening population, which then goes through selection. A mixture deconvolved from the enrolled baseline describes the selected distribution, not the screening population. Selecting from it again would truncate twice. "The same two-component mixture" is therefore not well defined for K-DPP without a further choice.
- K-DPP primary results are unchanged.

## 2026-11-30 — K-DPP mixture sensitivity for FPG and 2hPG; CHARLS reversion note; tracking aggregate outputs (rules logged before running)

**User decision: option (b).** In the simulated screening population, the between-person level of log FPG and log 2hPG becomes a two-component normal mixture (fixed at 2). HbA1c is unchanged.

**Kept exactly as in the current code:**
- Within-person SD (fitted for A/B, published for C/C-LT); residual correlations and AR(1) for B.
- Drift, IDRS pass, OGTT exclusion, cluster sizes, whole-person dropout, the missing-by-design rule.
- Cross-test dependence. The mixture enters through the Gaussian copula already used for CHARLS: each person's level keeps its normal score (and therefore its correlation with the other tests and the cluster), and takes the mixture as its marginal distribution.

**Calibration** (baseline only; no follow-up quantity is ever used).
- Targets: the enrolled baseline deciles (p10–p90) of log FPG and log 2hPG; the IDRS pass rate (59.1%); the OGTT exclusion share (202 of 1,209 = 16.7%).
- IDRS pass is drawn independently of glucose in the simulation, so it is met by construction and reported as a check.
- Free parameters, per glucose test: mixture weight, the gap between the two component means, the two component SDs, and the baseline drift for that test.
- With the copula, the existing between-person scale factor cancels for a test whose marginal is replaced. It is kept at its current value and has no effect on that test.
- Objective: the sum of squared differences between simulated and observed enrolled baseline deciles (log scale, values rounded as staged), plus 1,000 × (simulated exclusion share − 0.167)². The penalty enforces the selection target.
- Evaluated with common random numbers (fixed seed, 4 simulated trials per evaluation). Nelder–Mead, starting from a mixture with the current normal model's SD.
- After optimisation, drift for all visits is re-calibrated to observed means exactly as now (`calibrate_mu`).
- Null C uses this procedure. C-LT L1 and L2 share Null C's glucose parameters exactly (they differ only in the HbA1c CVA, and HbA1c is not used for selection), so they reuse Null C's mixture and only re-calibrate drift.

**Acceptance (pre-specified).** The enrolled baseline deciles of each glucose test and the exclusion share must fall inside the 95% simulation intervals (1,000 simulations).

**Validation** (not used for calibration): 12-month glucose diagnoses (observed 87) and the at-risk counts.

**Pre-commitment.**
- If a mixture null is accepted, it becomes the preferred analysis for that test in the paper, and the normal-model version is reported as superseded, as in CHARLS.
- If it is not accepted, the normal-model results stay, and the decile misfit is a stated limitation.

**Outputs.**
- FPG primary cells; 2hPG exploratory cells; FPG tipping point (a) under Null C, with the mixture re-calibrated at every grid point; reverters' test for FPG; validation and acceptance.
- All under A, B, C, C-LT L1 and C-LT L2, at n_sims = 1,000. Written to new files (`outputs/tables/mixture_*.csv`).
- K-DPP HbA1c outputs and all existing K-DPP files must stay byte-identical.

**CHARLS reversion note** (user decision). The classification stays "consistent", following the pre-specified branch. Note added to the table and the README: "becomes above if 2015 values are proportionally lower at higher concentrations (b < 0.95 under C, b < 0.97 under C-LT); the quantile-check CI (0.915–1.052) does not exclude this."

**Tracking.** These aggregate folders become tracked: `outputs/tables/paper/`, `outputs/figures/`, `outputs/charls/tables/`, `outputs/charls/figures/`.
- Before committing: no file may contain individual-level rows, and no table cell may be based on fewer than 5 people unless it is already in the paper's tables.
- Individual-level data and `outputs/data/` stay ignored.

## 2026-11-30 — K-DPP mixture result (FPG, 2hPG): not accepted; normal-model results stay

- **Calibration.** Nelder–Mead stopped on its relative-tolerance criterion after 241 (A), 269 (B) and 267 (C) evaluations. Final objectives: 0.019, 0.014 and 0.034. No further tuning, per the rule.
- **Acceptance** (`outputs/tables/mixture_acceptance*.csv`). Every exclusion share is inside its interval, but every null fails on deciles:
  - FPG: 4–5 deciles outside (p10 and p60–p90), under all five nulls.
  - 2hPG: 4–7 deciles outside under all five nulls.
  - No mixture null is accepted. Under the pre-commitment, the normal-model results stay, and the baseline decile misfit for FPG and 2hPG is a stated limitation.
- **Validation** (not used for calibration):
  - 12-month diagnoses (87) are inside under all mixture nulls.
  - FPG at-risk counts are fine.
  - HbA1c at-risk counts are overpredicted. HbA1c is unchanged, so this is the copula's effect on the selected sample.
  - 2hPG at-risk counts are overpredicted under C and C-LT.
- **Classification changes, mixture vs normal (reported only; not adopted):**
  - FPG progression 12→24 under A and B goes from "below" to "consistent".
  - 2hPG reversion 0→12 under C, C-LT L1 and C-LT L2 goes from "above" to "consistent".
  - No other change.
- **Found in passing: an existing K-DPP bug, not fixed** (K-DPP primary results are frozen).
  - In `kdpp_apply_dropout` (`datasets/kdpp/eligibility.R`), `.N` inside `pool[sample.int(nrow(pool), .N, ...)]` takes the pool's row count, not the stratum size.
  - The draws are recycled to the stratum size, which triggers data.table warnings: "Item 2 has 161 rows but longest item has 177; recycled".
  - It goes wrong in both directions.
  - When the donor pool is smaller than the stratum, the first patterns repeat in order.
  - When the pool is larger, the simulated IDs are recycled: some simulated people receive two donor patterns and are lost if either pattern is lost. This inflates dropout slightly in those strata.
  - Size of the effect not yet measured. The earlier check of complete visits, simulated against observed (869/870/784), passed.
  - It needs a decision from the user.

## 2026-12-01 — Correction: K-DPP dropout resampling (`kdpp_apply_dropout`)

- **Decision (user).** Fix the bug logged on 2026-11-30. Each stratum (arm x baseline FPG stage) now draws exactly its own size from the donor pool, with replacement, so each simulated person gets exactly one whole-person pattern.
- **Change.** The stratum size is captured as `n <- .N` before the donor pool is subset, and `sample.int(nrow(pool), n, replace = TRUE)` uses it. The same pattern in `analysis/91_ablation_oldspec.R` (diagnostic, off by default) is fixed the same way.
- **CHARLS.** `charls_apply_dropout` subsets a plain vector (`pool[sample.int(length(pool), .N, ...)]`), where `.N` is the stratum size. It was not affected and is unchanged.
- **Test.** `tests/testthat/test-dropout.R`: with mutually exclusive donor patterns, no simulated person is lost at two visits, and the simulated complete-visit share per stratum matches the pool within 4 binomial SEs, for a pool larger and a pool smaller than the stratum. The test fails on the old code.
- **Consequence.** Every simulated result changes: K-DPP all nulls, tipping, reverters, sensitivity, the mixture sensitivity, and the CHARLS results that use K-DPP outputs. Everything is rerun from raw data at n_sims = 1,000. The before/after table is in the report to the user, and the earlier outputs are in commit 9cee967.

## 2026-12-01 — K-DPP mixture: stop; normal-model results stand

- **Decision (user).** No further optimiser search.
- The K-DPP mixture failed acceptance for FPG and 2hPG under every null, with the same failing deciles as the normal model. By the pre-commitment, the normal-model results stand.
- The mixture results are kept as a supplementary sensitivity table, `outputs/tables/paper/TableS6_mixture_sensitivity.csv`, covering all FPG and 2hPG cells, mixture vs normal. It is labelled "not accepted; shown to test dependence on the shape assumption".
