# Extension: Wiener-type comparison, oracle alignment and independent calibration

This extension holds the analyses of Sections 2.13 and 3.13. They are post hoc: they were designed after the original test results were known. All new filters were selected on calibration data only, and no network was trained.

| Exhibit | File | Source |
| --- | --- | --- |
| Table 10 | `tables/Table_10.csv` | `results/Paired_Statistical_Results.csv` |
| Table S9 | `tables/Supplementary_Table_9_A.csv`, `_9_B.csv` | `manifests/calibration_qt.json`, `calibration_independent.json` |
| Table S10 | `tables/Supplementary_Table_10.csv` | `results/Orthogonal_Residual_Analysis.csv` |
| Table S11 | `tables/Supplementary_Table_11_A.csv` to `_11_D.csv` | `results/Paired_Statistical_Results.csv`, `Wiener_Comparison.csv` |
| Table S12 | `tables/Supplementary_Table_12.csv` | `results/Paired_Statistical_Results.csv` |
| Figure 10 | `figures/Figure_10` | `results/Orthogonal_Residual_Analysis.csv` |
| Figures S10 and S11 | `figures/Figure_S10`, `Figure_S11` | `results/Paired_Statistical_Results.csv` |

The rebuilt tables match the manuscript and the supplement in every cell. The manuscript version of Figure 10 omits the overall title.

## Reproduce from the aggregate results

Run from the repository root with the packages in `requirements.txt`:

~~~shell
python extensions/wiener_calibration/reproduce_tables.py --output build/wiener/tables
python extensions/wiener_calibration/reproduce_figures.py --output build/wiener/figures
~~~

## Reading the results

* Differences are variant minus comparator. For error endpoints, a positive Wiener-minus-inverse value favors the inverse response.
* `abs_1_minus_k` is the mean absolute gain error in Table 10. `gain_deviation` is the deviation of the summary gain from 1 in Table S11. The two endpoints differ.
* Intervals are 95% bootstrap intervals with 4000 paired draws over QT records or PTB-XL patients.
* The alignment analysis is an oracle: the lag is chosen with the clean reference.
* Independent calibration used one clean ECG from each of 80 PTB-XL patients outside the evaluation cohorts. It differs from the QT calibration in data source, window definition and noise condition as well as in patients.

## Code for the original analysis

`archive_code/Scripts/` contains the code that produced the aggregate files. It needs the private research archive, the frozen checkpoints and the public databases. Set `Q1_PREVIOUS` to the earlier analysis folder and `BW_SOURCE` to the research archive. From `archive_code/`, the order is:

1. `Scripts/calibrate.py`
2. `Scripts/ptb_wiener.py --calibration-only`
3. `Scripts/qt_q1.py oracle`, then `Scripts/qt_q1.py comparison`
4. `Scripts/ptb_wiener.py --cohort LVH`, then `--cohort Non-LVH`
5. `Scripts/ptb_results.py`
6. `Scripts/merge_results.py`

The scripts write to a `Work/` folder that holds record-level data and must stay private. `merge_results.py` is the result-merging part of the original final script; its internal report text was removed.

Raw ECGs, record- and beat-level values, record lists and network weights are not included. The manifests contain FIR filter coefficients, not network weights.
