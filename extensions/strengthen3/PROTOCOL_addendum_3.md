# Protocol addendum 3: naturally occurring baseline wander in PTB-XL

Status: **exploratory**, committed before any output on these recordings is computed and before the PTB-XL results of
addendum 2b were seen. No training. Frozen weights, inverse filters, x_lp cutoffs and spline setting.

## Recordings

* PTB-XL v1.0.3, 500 Hz, records with a non-empty `baseline_drift` field and empty `static_noise`, `burst_noise` and
  `electrodes_problems` fields. They were excluded from the manuscript cohorts by this label.
* Overlap of patients with the LVH and non-LVH cohorts is reported. Overlapping patients are kept, because nothing is
  fitted or selected on either set; a sensitivity analysis leaves them out.
* Same reading, resampling, R-peak detection (lead II) and exclusion rules as in the main analysis (finite signal, at
  least 3 usable beats). Exclusions are listed.

## What is not computed

There is no clean reference. SSD, ST error and voltage-criterion accuracy are **not** computed.

## Gain relative to the recorded beat

* For each beat and lead, the recorded signal and the output receive the same correction: the straight line through the
  mean of the 20 ms before the fixed QRS window (R - 60 to R + 80 ms) and the mean of the 20 ms after it is subtracted.
* k_raw is the least-squares scale of the corrected output on the corrected recorded signal. Seeds are averaged per beat,
  then the median over beats gives one value per ECG and lead.
* |H(f)| uses the 52-sample window of the manuscript with the recorded signal as reference, 25-40 Hz band mean.
* Limit known in advance: the recorded signal contains other noise. A method that removes real high-frequency noise also
  lowers |H| relative to the recorded signal. |H| is therefore an upper bound on the loss of signal in this band.

## Validation of the measure, before the real recordings are processed

* Data: 200 quality-clean PTB-XL ECGs (all four noise fields empty), one per patient, drawn with seed 1 from patients who
  are in neither cohort and have no drift-labelled record. Wander from the test half is added at a = 0.5, 1.0, 1.5 and 2.0.
* Bias = median k_raw - median k_clean, where k_clean uses the same line correction with the clean ECG as reference.
* Acceptance: |bias| <= 0.01 for every method at every level. If a method or level fails, the bias is reported and
  differences smaller than the largest bias are not interpreted. The measure is not tuned afterwards.

## Outcomes and statistics

* Methods: recorded signal, the 12 classical variants of 2b, and for the four transfer models the raw output, inverse
  response, phase-locked output and x_lp at the frozen cutoff.
* Primary leads: II and V5 pooled. Secondary: only the leads named in the `baseline_drift` field (parsed from the German
  free text; records that cannot be parsed are counted and left out of this analysis).
* Outcomes: median k_raw; median over ECG-lead pairs of |1 - k_raw|; 25-40 Hz |H| and its loss |1 - |H||; power of the
  output below 0.5 Hz with and without the segment mean. Low power is not automatically better: 2b and Task 1 showed
  that part of this band belongs to the reference itself.
* Contrasts: every method minus FIR 0.67 Hz, patient bootstrap (4000 draws, seed 20261211), centered p-values, Holm per
  lead set and outcome.
* Severity: peak-to-peak of the 0.5 Hz low-passed recorded signal divided by the peak-to-peak of the median beat. The
  primary outcomes are repeated in the upper third.
* No decision rule was requested. The manuscript finding is called reproduced on natural wander for a model if its raw
  output has a median k_raw whose 95% CI lies below 1 - (largest validation bias of that model) and a 25-40 Hz loss
  significantly larger than that of the FIR.
