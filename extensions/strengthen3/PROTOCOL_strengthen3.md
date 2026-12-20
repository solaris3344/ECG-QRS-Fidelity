# PROTOCOL strengthen3: when does a deep baseline-wander filter beat a 0.67 Hz FIR?

Status: **exploratory**. The QT test records and the PTB-XL cohorts were already analysed for the
manuscript, so every test result below is post hoc with respect to those data, even where the settings
are chosen on validation data. This file is committed before any Task 1 or Task 2 test analysis is run.
Task 0 (reproduction of published numbers from archives, no new analysis) was run before this commit;
its script and output are committed together with this protocol.

Reviewer question: a simple zero-phase 0.67 Hz FIR keeps Cornell disagreement at 1.16%, whereas the
corrected DeepFilter stays at 10.52%. When, if ever, is the deep model useful?

## Frozen elements

* Weights: the existing checkpoints (`models/zoo`, `models/robust`, `models/stageC/DeScoD_s1`), three
  seeds per repository model and one DeScoD-ECG seed. No retraining in Tasks 0 to 3.
* QT split (14 test records, `pilot.TEST`), continuous test segments (`results/step1/outputs_test.pkl`,
  36 segments x 3 levels = 108 instances) and continuous development segments
  (`results/step1/outputs_dev.pkl`, 7 development records, 21 segments x 3 levels = 63 instances,
  noise from the first half of channel 1).
* PTB-XL cohorts: 1720 LVH-statement ECGs and 997 ECGs without an LVH statement, as in
  `measure_ptb.cohort_for`.
* Inverse-response filters: `results/strengthen2/filter_selection.json` at HEAD (checked by
  `experiment_common.selected_filters`). Phase-locked post-processing: `rv.FC = 2 Hz`, `rv.MU = 0`,
  `rv.GAM = 1000`, R peaks detected on the noisy signal (lead II in PTB-XL).
* Zero-phase 0.67 Hz FIR: `rv.fir067` (1441 taps, Kaiser beta 3.4, forward and backward).

### Noise levels that did not exist before

* QT continuous, a = 0.5, 1.0, 1.5: the archived 108 instances, unchanged.
* QT continuous, a = 0.2 and 2.0: for each of the 36 segments, the archived a = 0.5 noise realization is
  rescaled, `y = x + a * (y_0.5 - x) / 0.5`. This is the construction of the manuscript's clean-input
  control. For a = 0.2 the existing control outputs in `BW_QRS_Final_Enhancement/Work/a1_Continuous_*_0.2.npz`
  are reused only after checking that their inputs are reconstructed exactly; otherwise they are recomputed.
* PTB-XL, a = 0.5, 1.0, 1.5, 2.0: `stage1_ptbxl.make_noise` draws one offset per level from a generator
  seeded with `[20261206, ecg_id]`. The levels are extended to (0.5, 1.0, 1.5, 2.0) with the same generator,
  so the first two offsets are identical to the archived ones (checked against
  `results/strengthen/ptbxl_noise_offsets.csv` and the archived offsets for every ECG; any difference stops
  the run). The new levels get the third and fourth draws.

## Statistics (as in the manuscript)

* QT: paired record-cluster bootstrap, 4000 draws (`qt_metrics.Clusters`, seed 20261211), percentile 95% CI.
* PTB-XL: paired patient-cluster bootstrap, 4000 draws (`patient.Resampling`, seed 20261211), percentile 95% CI.
* p-values: total voltage disagreement uses the manuscript's two-sided patient-level Monte Carlo sign-flip test.
  Continuous outcomes use a centered bootstrap p-value, `p = (1 + #{|d* - d_hat| >= |d_hat|}) / (B + 1)`.
* Holm adjustment within each family defined below.
* "Deep method significantly better than FIR" means Holm-adjusted p < 0.05 and the 95% CI of
  (method minus FIR) entirely below 0; "significantly worse" means Holm p < 0.05 and the CI entirely above 0.
  All outcomes are oriented so that lower is better.

## Task 1: conditions in which the deep model beats the FIR (no training)

* Methods: noisy input (reference only), zero-phase 0.67 Hz FIR, and for every deep model the uncorrected
  output, the global inverse-response correction and phase-locked post-processing.
* Deep models: QT continuous: Vanilla L, Vanilla NL, LANL, DeepFilter (3 seeds), DeScoD-ECG (1 seed).
  PTB-XL: the four transfer models (Vanilla L, Vanilla NL, LANL, DeepFilter; 3 seeds averaged).
  DRNN and FCN-DAE are excluded because they fail on continuous signals (manuscript Section 3.5).
* Levels: QT a = 0.2, 0.5, 1.0, 1.5, 2.0; PTB-XL a = 0.5, 1.0, 1.5, 2.0.
* Outcomes:
  * residual baseline-band MSE below 0.5 Hz (`qt_metrics.waveform` definition: one-sided error power below
    0.5 Hz divided by N^2), per QT instance, and per PTB-XL ECG averaged over the 10 analysed leads;
  * ST error: QT, |ST(J+60 ms)| difference at annotated beats (`pilot.st_value`); PTB-XL, the manuscript's
    fixed-window ST proxy in leads II and V5;
  * |1 - k| per beat (QT annotated QRS; PTB-XL fixed window, leads II and V5);
  * 25-40 Hz band loss |1 - mean |H(f)|| (QT pooled over beats; PTB-XL lead II, pooled);
  * PTB-XL only: total Cornell and Sokolow-Lyon disagreement D with the clean ECG, in both cohorts.
* Contrast: method minus FIR, paired.
* Holm families: QT, one family per outcome over all model x variant x level contrasts (5 x 3 x 5 = 75);
  PTB-XL, one family per cohort x outcome (4 x 3 x 4 = 48).
* Output: a table of every contrast, and separate lists of the conditions where a deep method is
  significantly better and significantly worse than the FIR.
* Figure: one panel per PTB-XL noise level, x = mean baseline-band MSE (log scale), y = total Cornell
  disagreement in the LVH-statement cohort; a second figure for Sokolow-Lyon.

## Task 2: subtract only the low-frequency noise estimate (no training)

* With noisy input y and model output x_hat: `x_lp = y - LP_fc(y - x_hat)`.
  `LP_fc` is a linear-phase low-pass FIR, `firwin(1441, fc, window=("kaiser", 3.4), fs=360)`, applied once
  with centred convolution and 1441-sample reflective padding, so it has zero phase. In PTB-XL it is applied
  per lead, with x_hat the seed-specific output, then voltages are averaged over seeds as for other methods.
* Candidates fc = 0.67, 1, 1.5, 2, 3 Hz.
* Selection, per deep model, only on the continuous QT development cases (63 instances, 7 records,
  a = 0.5, 1.0, 1.5 pooled): among candidates whose median k over development beats lies in [0.99, 1.01],
  the one with the lowest mean ST error. If no candidate lies in that interval, this is reported, the interval is
  not widened and x_lp is not evaluated on test data for that model. The development records also supplied
  training windows, so development k may be optimistic; this is noted, not corrected.
* The selection is written to `task2_selection.json` and committed before any x_lp test output is computed.
* Test: x_lp is added as a fourth variant to every Task 1 analysis (same families, which then have
  5 x 4 x 5 = 100 QT and 4 x 4 x 4 = 64 PTB-XL members). Task 1 conclusions are reported from the
  Task 1 families without x_lp; the x_lp results come from the extended families.
* Also reported: x_lp versus inverse correction and versus phase-locked post-processing (paired, same
  bootstrap, Holm within each cohort x outcome x comparator family).

### Decision rule K1 (DeepFilter)

"The deep model helps without distorting voltage" is concluded only if both hold:

1. PTB-XL LVH-statement cohort, a = 0.5: the upper limit of the 95% CI of the Cornell total-disagreement
   difference (x_lp minus FIR) is below 1 percentage point;
2. QT continuous test, a = 0.5: the baseline-band MSE or the ST error of x_lp is significantly lower than that
   of the FIR (CI entirely below 0 and Holm p < 0.05, Holm over these two contrasts).

If either fails, K1 is reported as not met.

## Reporting

Negative results are reported as they are. No numbers are imputed; missing results are stated as missing.
Deviations from this protocol are listed in `results_strengthen3.md` with their reason.
