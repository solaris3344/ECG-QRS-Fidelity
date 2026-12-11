# ECG-QRS-Fidelity

Reproduction package for *Frequency-Dependent QRS Attenuation in Deep ECG Baseline Wander Removal: Effects on Voltage Criteria and Inverse-Response Correction*.

The study asks whether denoisers that reduce baseline wander preserve the QRS waveform and ECG voltage criteria. It evaluates seven frozen neural denoisers and three classical filters on QT Database signals, then evaluates voltage-criterion agreement with the clean reference in PTB-XL.

## Main findings

- On the matched QT native-window subset at zero added wander, median QRS gain across the deep models was **0.890–0.996**. Four of the seven record-cluster 95% confidence intervals were entirely below 1.
- Amplitude scaling accounted for **30.8–56.2%** of normalized QRS error energy in the original native benchmark. This decomposition uses the original contaminated test inputs, separate from the clean-input control.
- In PTB-XL, the global inverse response lowered total voltage-criterion disagreement in **37 of 48** conditions versus the original output and **35 of 48** versus scalar correction. The conditions reuse observations. The endpoint measures agreement with the clean ECG's voltage criterion.

## Install and run from aggregate results

Python 3.11 or newer is required. The reproduction run was verified on Python 3.13.13. No GPU, raw ECG, checkpoint, or network access is needed once the Python dependencies are installed.

~~~shell
python -m venv .venv
# POSIX shells
source .venv/bin/activate
# PowerShell alternative
# .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python scripts/reproduce.py
~~~

Use --only tables or --only figures to run individual exports. Outputs are written under build/ by default. The shipped result files are read-only inputs.

| Artifact | Data source and reproduction route |
| --- | --- |
| Tables 4, 5, 8, 9A–C | Recomputed display values from the full-precision aggregate CSVs and voltage-component JSON. The runner compares the cells against the final manuscript snapshot. |
| Tables 1–3, 6, 7 and supplementary tables S1–S8 | Exact display-level CSV exports from the final Word documents. The runner copies the frozen snapshots. Underlying available aggregates are in results/analysis/. |
| Figures 5–10 | Re-rendered from final aggregate CSVs using the analysis plotting code. |
| Figures 3–4 and S1–S9 | Re-rendered from archived summary curves, interval endpoints and boxplot statistics. Styling can differ from the manuscript. The plotted values are preserved. |
| Figure 1 | Included as a workflow schematic. |
| Figure 2 | An individual ECG illustration. Recreate it privately from the original archive when authorized. |

The figures/published/ directory contains the retained manuscript versions. The renderer creates 600 dpi PNG and TIFF plus PDF. See [figure mapping](manifests/figures.json), [historic source mapping](manifests/historical_sources.csv) and [analysis provenance](manifests/experiment.json).

## Data and frozen checkpoints

| Source | Use |
| --- | --- |
| [QT Database 1.0.0](https://physionet.org/content/qtdb/1.0.0/) | ECG recordings and QRS annotations for the benchmark and the matched native-window control |
| [MIT-BIH Noise Stress Test Database 1.0.0](https://physionet.org/content/nstdb/1.0.0/) | Recorded baseline wander and the fixed channel/half split |
| [PTB-XL 1.0.3](https://physionet.org/content/ptb-xl/1.0.3/) | External voltage-criterion evaluation using 500 Hz records, resampled to 360 Hz |
| [PTB-XL+ 1.0.1](https://physionet.org/content/ptb-xl-plus/1.0.1/) | Archived 12SL waveform-duration sensitivity context |

[DeepFilter upstream](https://github.com/fperdigon/DeepFilter) and [DeScoD-ECG upstream](https://github.com/HuayuLiArizona/Score-based-ECG-Denoising) provide the reference implementations. To reproduce the manuscript’s inference, obtain the exact study checkpoints from the authors through an authorized channel and verify them against [the checkpoint inventory](configs/checkpoints.json). Upstream example checkpoints can differ from the frozen study checkpoints. The original architecture keys are in [model settings](configs/models.json). Each input checkpoint and its seed is identified by SHA-256. Third-party code and model checkpoints are external dependencies. See [licensing](LICENSE).

## Replay on a complete local research archive

The aggregate reproduction above is self-contained. Exact raw-signal replay uses the original study archive, its architecture adapters, the matching model checkpoints, preprocessed arrays, archived predictions and measurement caches. The replay scripts are entry points into that archive. They expect a trusted, local copy of the archive because it contains Python code and pickle caches. A download of the public datasets and upstream repositories alone does not recreate that archive. See [archive requirements and command order](manifests/ARCHIVE_REPLAY.md).

## Metrics

Let x and x̂ be isoelectric-corrected QRS vectors from the clean and processed ECG. The least-squares gain is k = ⟨x, x̂⟩ / ‖x‖². The normalized error energy equals (k − 1)² plus ‖x̂ − kx‖² / ‖x‖². The first term measures amplitude scaling. The second measures residual error orthogonal to the clean waveform. The scaling share divides mean scaling energy by mean total normalized error energy.

The effective response H(f) is the ratio of the pooled output–reference cross-spectrum to the pooled reference power. G(f) is the square root of the ratio of pooled output power to reference power. Estimates use a 52-sample Hann-tapered window around R, sampled at 360 Hz. The 512-point FFT gives a denser grid and does not increase the underlying spectral resolution. Whole-signal sum of squared distances (SSD) measures a different error component.

If N₊→₋ clean-positive records become negative and N₋→₊ clean-negative records become positive, total disagreement is (N₊→₋ + N₋→₊)/N and net change in positivity is (N₋→₊ − N₊→₋)/N. The QT follow-up resamples records, and the PTB-XL analysis resamples patients. The comparative intervals keep methods paired within each bootstrap draw.

## Citation and release

The manuscript title is recorded in [CITATION.cff](CITATION.cff). The release citation, repository URL and licensing of study-authored material await author approval. Draft Code Availability language is in [CODE_AVAILABILITY.md](CODE_AVAILABILITY.md).
