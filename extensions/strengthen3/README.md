# Extension: classical comparators, low-frequency subtraction and external validation

This extension adds the analyses of Sections 2.14 to 2.17 and 3.14 to 3.17 of the manuscript. No network was trained. All weights, filters and cutoffs were frozen.

| Stage | Question | Protocol | Main tables |
| --- | --- | --- | --- |
| Tasks 0 to 2 | Comparison with classical filters for wander amplitudes up to a = 2.0; low-frequency subtraction | `PROTOCOL_strengthen3.md` | `task0_*`, `task12_*`, `task1_*`, `task2_*` |
| Task 2b | ST controls, other classical filters, effect of the cutoff | `PROTOCOL_addendum_2b.md` | `task2b_*` |
| Task 3 | PTB-XL records with natural baseline wander | `PROTOCOL_addendum_3.md` | `task3_*` |
| Task 5a | External validation in 1851 ECGs (Georgia, Chapman-Shaoxing, Ningbo) | `PROTOCOL_5a.md`, `PRE_RESULTS_5a.md` | `task5a_*` |
| Addendum 6 | Phase-locked post-processing of classical noise estimates; exploratory, not in the manuscript | `PROTOCOL_addendum_6.md` | `task6_*` |

Tasks 1, 2, 2b, 3 and addendum 6 used test data that had been examined before, so they are exploratory. The Task 5a hypotheses, margins and analysis code were fixed before the external data or results were accessed.

## Main results

* Low-frequency subtraction missed its preset criterion for DeepFilter in PTB-XL: Cornell disagreement was 2.03 percentage points above the 0.67 Hz FIR filter (95% CI 1.22 to 2.95; limit 1 point).
* External data: uncorrected networks raised Cornell disagreement by 9.2 to 18.6 points over the FIR filter. With a 1 Hz cutoff, low-frequency subtraction was non-inferior for three networks. DeepFilter at 2 Hz was not (0.65 points, 0.05 to 1.24).
* A median filter followed by the same low-pass step gave an equivalent ST error (margin 0.01 mV) without a network.
* Addendum 6: phase-locked DeepFilter had a lower ST error than the phase-locked median filter by 0.001 to 0.012 mV in PTB-XL. None of the 32 voltage contrasts was significant.

## Reading the tables

Differences are method minus comparator. ST errors are in mV and disagreements in percent or percentage points. `Raw` or `Uncorrected` is the network output. `x_lp`, `LP1` and `LP2` denote low-frequency subtraction (selected cutoff, 1 Hz, 2 Hz). `LANL` is Multibranch LANL and `DeepFilter` is Multibranch LANLD. Intervals are 95% bootstrap intervals over patients (PTB-XL), records (QT, external data); `lo90` and `hi90` are 90% limits.

## Reproduce

Without any raw data, the figures of Tasks 2b, 3 and 5a can be redrawn from the aggregate tables:

~~~shell
python extensions/strengthen3/figures_from_tables.py --out build/strengthen3
~~~

The other scripts need the private research archive, the frozen checkpoints and the public ECG databases, and expect the archive layout (`results/strengthen3/` inside the archive, with the earlier analysis folder next to it). `s3common.py` lists these locations.

## History and what is left out

The commits of this folder were copied from the private research repository with their original order, messages and dates. Files were filtered, so the hashes differ. `COMMIT_MAP.csv` links both hashes; hashes quoted inside the protocols are the original ones. Dates come from the private repository and are not independently certified. The code commit of addendum 6 (`a402d3c`) followed a trial on 80 ECGs and the start of the full run, but preceded any comparison result.

Raw ECGs, record-level predictions and measurements, record lists, model weights, manuscript drafts and internal reports are not included. Scripts that read `task5a_records.csv` or files under `work/` therefore need the archive.
