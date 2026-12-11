# Frozen archive replay

This path is optional. The tested, self-contained path is
python scripts/reproduce.py. Replay uses an external trusted research archive
organized as described below. The archive bootstrap and imports were checked
with the original environment. No new inference or model training was run
for the repository verification.

## Required archive contents

| Relative directory | Expected inputs |
| --- | --- |
| src/ | Original robust_v2.py, pilot.py, zoo architecture adapters and the prediction, overlap-add and measurement helpers |
| DeepFilter_orig/ | DeepFilter source, local checkout cbe65b0e7a6cfa1c8ef6df99bcdb0c1e368e7d2c |
| ext/descod/ | DeScoD-ECG source, local checkout f32cd5a47bd99e6064a894711af49366e627b748 |
| models/ | The 19 frozen checkpoints listed in configs/checkpoints.json |
| data/ | Original processed QT dataset_nv1.pkl, NSTDB, and PTB-XL metadata and signals |
| results/robust_v2/ | Native annotation map and frozen native/continuous predictions |
| results/step1/ | Archived QT continuous cases with noise offsets and beat picks |
| results/strengthen/ | Original PTB-XL cohort selection and baseline results |
| results/strengthen2/ | Calibration coefficients, PTB-XL cohort catalogues and trusted per-record measurement chunks |

Use the original inference environment when possible. It uses NumPy, SciPy,
pandas, WFDB, scikit-learn, NeuroKit2, PyYAML, Keras with the Torch backend and a
CUDA-enabled PyTorch build for diffusion. requirements.txt covers the
aggregate run only. The original cohort catalogues and caches are not
distributed. See historical_sources.csv for input-to-exhibit provenance.

## Order

Use an archive supplied or approved by the authors. Each command below takes
the same --archive path. The default private destination is build/archive/.
Results from earlier stages can be supplied as existing cache files in that
destination. Verify archive checkpoints using the SHA-256 values in
configs/checkpoints.json.

~~~shell
python scripts/replay_archive.py check --archive /path/to/research-archive
python scripts/replay_archive.py qt-neural --archive /path/to/research-archive
python scripts/replay_archive.py qt-classical --archive /path/to/research-archive
python scripts/replay_archive.py qt-diffusion --archive /path/to/research-archive
python scripts/replay_archive.py qt-low-noise-metrics --archive /path/to/research-archive
python scripts/replay_archive.py qt-correction --archive /path/to/research-archive
python scripts/replay_archive.py qt-filters --archive /path/to/research-archive
python scripts/replay_archive.py ptb-inference --archive /path/to/research-archive
python scripts/replay_archive.py ptb-paired --archive /path/to/research-archive
python scripts/replay_archive.py ptb-waveform-intervals --archive /path/to/research-archive
python scripts/replay_archive.py ptb-waveform-correction --archive /path/to/research-archive
~~~

ptb-paired writes a patient-level inventory under the private output tree.
Keep the tree outside published material. The optional legacy-example step
invokes the archive's original plotting code and writes individual QT
illustrations to the private output. These figures are excluded from the
repository. The read-only aggregate package already contains the resulting
Table 5 patient-cluster intervals.


To regenerate the Table 5 patient-cluster intervals from archived voltages,
run the following after ptb-paired. It reads only already measured voltages
and the local patient inventory.

~~~shell
python src/replay/component_intervals.py /path/to/research-archive build/archive/Tables/A4_patient_inventory.csv build/archive/Tables/PTB_voltage_component_intervals.json
~~~
