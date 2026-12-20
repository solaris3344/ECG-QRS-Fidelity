# Protocol 5a: external confirmation

Committed before any external header or signal was downloaded or read. This is the last experiment. Tasks 4a and 4b and any
new model are cancelled. The design uses everything learned from QT and PTB-XL, so it is confirmatory only with respect to the
external data.

## Data

* PhysioNet/Computing in Cardiology Challenge 2021, version 1.0.3 (CC BY 4.0): `georgia`, `chapman_shaoxing` and `ningbo`.
* Candidates: header carries SNOMED CT 164873001 (left ventricular hypertrophy). "Left ventricular high voltage" (55827005) and
  "ventricular hypertrophy" (266249003) do not count as LVH.
* Sources are reported separately first (Georgia; Chapman + Ningbo), then combined. **Decisions are made on the combined set.**
  The separate results show whether a finding holds in both sources.

## Exclusions

The computable rules of the PTB-XL analysis are applied unchanged: 500 Hz and 5000 samples, all 12 leads, finite signal, at least three
detected R peaks in lead II and at least three beats whose fixed window fits. Known sex is needed for the Cornell criterion.
PTB-XL also used human noise labels; these sources have none, so that rule cannot be applied. A record with a constant signal in any
of the 10 analysed leads is also excluded, because noise cannot be scaled to it.

Duplicates: all candidates are compared with each other and with all PTB-XL records at signal level. Leads II, V2 and V5 are
band-passed (0.5-40 Hz), resampled to 100 Hz and cross-correlated over all lags with at least 5 s of overlap. A pair is a duplicate if the
normalized correlation is at least 0.95 in lead II and, at the same lag, at least 0.95 in V2 and V5. Candidates matching PTB-XL are
excluded; within the external data the first record in alphabetical order is kept. Repeated recordings of one patient at
different times cannot be found this way.

**Flow and power after these exclusions are committed before any method output is computed.**

## Frozen settings

Weights (three seeds), x_lp cutoffs (Vanilla L, Vanilla NL, LANL 1 Hz; DeepFilter 2 Hz), FIR 0.67 Hz, median filter (200 + 600 ms) with
the 1 Hz low-pass step, measurement windows, voltage thresholds and the NSTDB test half. Noise offsets come from the PTB-XL generator seeded
with the CRC-32 of the record name. Inference batch size 64.

## Hypotheses (per model, no joint requirement)

* **H1 (primary, replication of the main finding), a = 0.5.** For the raw model output, (i) total Cornell disagreement is higher than for
  the FIR and (ii) the 25-40 Hz loss |1 - mean |H|| in lead II is larger than for the FIR. Both are required: the p-value of a model is the larger of the
  two two-sided p-values (record-level sign flip for (i), centered bootstrap for (ii)), with both differences above 0. Holm over four models, alpha 0.05.
* **H2 (primary, safe use), a = 0.5.** x_lp is non-inferior to the FIR in total Cornell disagreement with a margin of 1 percentage point.
  One-sided centered bootstrap p-value for H0: difference >= 1; Holm over four models, alpha 0.025. The two-sided 95% CI is reported.
* **H3 (secondary), a = 1.0.** The ST proxy error of x_lp is equivalent to that of the median filter with the 1 Hz low-pass step within +-0.01 mV.
  Two one-sided tests; the p-value is the larger one; Holm over four models, alpha 0.05. The 90% CI is reported.
  **The margin was chosen after the PTB-XL results were seen** (differences of 0 to 0.0035 mV at a = 1.0) **and before the external data were seen.**
  It is one tenth of the 0.1 mV ST threshold used clinically.
* H1 and H2 answer separate questions and are not adjusted for each other.

### Expected failure, written in advance

DeepFilter keeps its 2 Hz cutoff. In PTB-XL its Cornell disagreement was 2.03 points above the FIR, so **it will most likely fail H2**. Its result with a 1 Hz cutoff
is reported descriptively only and supports no decision.

## Secondary and descriptive

* Sokolow-Lyon disagreement and median k for the same contrasts, with 95% CIs (no decision).
* ST error of the FIR next to x_lp and the median method (descriptive).
* Sensitivity: H1 to H3 after excluding records whose reference itself wanders strongly, that is, above the 95th percentile of the PTB-XL
  cohorts (`task5a_frozen_threshold.json`, frozen now).

## Statistics

4000 bootstrap draws, seed 20261211, stratified by source in the combined analysis. Georgia has no patient identifiers, so **records are resampled**;
repeated patients would make its intervals too narrow. This is a limitation. Chapman + Ningbo reports one record per patient.

## Reporting

Every hypothesis is reported for every model whatever the result. No setting is changed after the external results are seen.
