# Protocol addendum 6: phase-locked post-processing of classical noise estimates

Status: **exploratory**. Committed before any phase-locked classical output was computed. All QT and PTB-XL test data and the results of
phase-locked DeepFilter and of the unprocessed classical methods on them have been seen (Tasks 1 and 2b). No training, no model inference.

## Question

Is the ST and voltage performance of phase-locked DeepFilter due to the network, or is it also reached when the same post-processing is
given the noise estimate of a simple filter?

## Methods

* Post-processing unchanged: `rv.FC` = 2 Hz, `rv.MU` = 0, `rv.GAM` = 1000, same operators, R peaks detected on the noisy signal (lead II in PTB-XL).
  Only its input changes: the output of the median filter (200 + 600 ms) or of the FIR 0.67 Hz replaces the network output.
* Comparator: phase-locked DeepFilter, three seeds, from the 2b archive (PTB-XL) and the cached QT outputs.
* Data: both PTB-XL cohorts and the continuous QT test set, a = 0.5, 1.0, 1.5, 2.0, with the archived noise. a = 0 is computed for the distortion floor only.
* The recomputed unprocessed FIR and median outputs must reproduce the 2b voltages and ST errors for every ECG; otherwise the run stops.

## Outcomes and tests

* Total ST error (QT: J + 60 ms; PTB-XL: fixed-window proxy); in PTB-XL also total Cornell and Sokolow-Lyon disagreement. QT has one channel, so it has no voltage criteria.
* Contrast: phase-locked DeepFilter minus phase-locked classical method, paired. Negative values favour DeepFilter.
* Statistics as before: 4000 bootstrap draws by patient (PTB-XL) or record (QT), 95% CI, sign-flip p-values for disagreement and centered
  bootstrap p-values for ST. Holm within each data set x outcome over 2 classical methods x 4 levels (8 contrasts).
* Reading, fixed now: the network adds something at a level if DeepFilter is significantly lower than **both** phase-locked classical methods.
  Whether the 95% CI of an ST difference lies within +-0.01 mV (the margin of protocol 5a) is reported descriptively.
* Descriptive: each phase-locked classical method next to its unprocessed version and next to the median filter with the 1 Hz low-pass step.

Every result is reported whatever its direction. K1, K2 and H1 to H3 are not changed.
