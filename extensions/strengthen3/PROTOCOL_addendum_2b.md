# Protocol addendum 2b: is the ST benefit real, and does it come from the model?

Status: **exploratory**, committed before any 2b output is computed. K1 stays "not met". Task 1 and 2 test
results (including ST errors of the FIR and of x_lp) have been seen; the classical comparators below have not
been run. The x_lp cutoffs in `task2_selection.json` stay frozen. No training.

## ST outcome and its checks

* Definitions are unchanged. QT: `pilot.st_value` (mean of 3 samples at QRS offset + 60 ms minus the isoelectric
  mean) at the annotated positions of the reference. PTB-XL: fixed-window ST proxy, leads II and V5. The
  measurement positions come from the reference ECG and are identical for every method.
* Check 1: adding a constant to any output must not change its ST error (tolerance 1e-9 mV).
* Check 2: the ST code path is the same function for all methods; the unfiltered input at a = 0 must give 0.
* **Distortion floor**: ST error of every method at a = 0 (clean reference as input).
* **Wander-induced ST error** (secondary): |ST(output at a) - ST(output at 0)| per beat and seed. It removes the
  part of the error that a method already has without wander. The primary outcome remains the total ST error.

## Classical methods

R peaks for the spline are detected on the noisy signal with `aipw.detect_r_peaks` (lead II in PTB-XL).

1. FIR 0.67 Hz: `rv.fir067`, unchanged.
2. FIR 0.5 Hz: same design (1441 taps, Kaiser 3.4, forward and backward, same padding), cutoff 0.5 Hz.
3. Median: 200 ms then 600 ms moving median (73 and 217 samples), reflected edges; the result is subtracted.
4. Spline: cubic spline through isoelectric anchors. Each anchor is the mean of 7 samples (20 ms) centred d ms
   before a detected R peak; constant extrapolation outside the outer anchors; linear interpolation for 2 or 3
   anchors, the segment median for fewer than 2. d is selected from 60, 70, 80, 90, 100 ms.

Low-pass control: for each classical method with noise estimate n = y - output, `y - LP_fc(n)` with the same LP_fc
as x_lp, at fc = 1 and 2 Hz (the two cutoffs selected for the deep models).

## Selection on the 63 QT development cases (a = 0.5, 1.0, 1.5 pooled)

* Spline d: among values with median k in [0.99, 1.01], the lowest mean ST error.
* **Best classical method** (K2 comparator): the same rule over the four classical methods (spline at its selected d).
* **Best classical method with low-pass variants** (secondary comparator): the same rule over all 12 variants
  (4 methods, each without LP, with fc = 1 and with fc = 2).
* Methods outside the k interval are not eligible. The selection is committed before testing.

## Test

* PTB-XL, both cohorts, a = 0, 0.5, 1.0, 1.5, 2.0. Offsets for a > 0 are those of Task 1 and are checked again.
* QT continuous test, a = 0, 0.2, 0.5, 1.0, 1.5, 2.0 (secondary).
* Methods: noisy input, 12 classical variants, and for the four transfer models the raw output, phase-locked
  post-processing and x_lp at the frozen fc. DeScoD-ECG is included in QT only.
* Outcomes: total ST error, wander-induced ST error, Cornell and Sokolow-Lyon disagreement (PTB-XL).
* Statistics as in the main protocol. Contrasts at a > 0:
  * A: deep variants minus the best classical method (family: cohort x outcome);
  * B: x_lp minus the low-pass control of each classical method at the model's own fc (family: cohort x outcome).
    This isolates the model's contribution, because the low-pass step is identical;
  * C: classical variants minus FIR 0.67 Hz (family: cohort x outcome).

### Decision rule K2

Primary data: PTB-XL LVH-statement cohort, a = 1.0, total ST error, x_lp (frozen fc) minus the best classical method.
Holm over the four models. A model meets K2 if Holm p < 0.05 and the 95% CI is entirely below 0.
"The deep model adds benefit for ST" is concluded only if **all four** models meet it; otherwise K2 is reported as
not met, with the per-model result. The same test against the secondary comparator is reported as a sensitivity
analysis and does not change the K2 verdict. The cohort without an LVH statement is a secondary replication.

## Why DeepFilter is worse than the other three models (diagnostic, PTB-XL)

* Low-frequency estimation error per lead: RMS of LP_fc(x_hat - x), mean removed, at fc = 1 and 2 Hz for every model,
  10 analysed leads.
* To separate the model from its cutoff, x_lp is also computed for every model at both 1 and 2 Hz. These are
  diagnostics: the frozen fc, K1 and K2 are not changed by them.
* Processed minus reference voltage components (SV1, RV5, RV6, RaVL, SV3) are stored for the same variants.

## Note added after selection, before testing

The rule selected **FIR 0.67 Hz** as the best classical method. Its PTB-XL ST contrasts with x_lp at a = 1.0 were already
reported in Task 2 (all four models significantly lower). The primary K2 test is therefore not a new test: its outcome was
known when this comparator was selected. The secondary comparator, **median filter + LP 1 Hz**, has not been run on any test
data and carries the new information. Both will be reported side by side.
