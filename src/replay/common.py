import os
os.environ.setdefault("KERAS_BACKEND", "torch")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import pickle
import json
from pathlib import Path

import numpy as np

ROOT = Path(os.environ["BW_SOURCE"]).expanduser().resolve()
OUT = Path(os.environ["BW_OUTPUT"]).expanduser().resolve()
ARCH = ROOT / "results/strengthen2"
RV = ROOT / "results/robust_v2"
PRED = RV / "pred"
WORK = OUT / "Work"
TABLE = OUT / "Tables"
FIG = OUT / "Figures"
sys.path[:0] = [str(ARCH), str(ROOT / "results/strengthen"), str(ROOT / "src"),
                str(ROOT / "DeepFilter_orig")]

import robust_v2 as rv
import pilot

DEEP = [*rv.DEEP_B, "DeScoD-ECG"]
CONT = DEEP[2:]
CLASSIC = rv.CLASSIC
FS = rv.FS
LEVELS = (0., .1, .2, .5)
FILTER = json.loads((ARCH / "filter_selection.json").read_text(encoding="utf-8"))
LABEL = {"Multibranch LANLD": "DeepFilter", "Multibranch LANL": "LANL", "DRNN (b)": "DRNN",
         CLASSIC[0]: "Repository FIR", CLASSIC[1]: "Repository IIR", CLASSIC[2]: "Zero-phase FIR"}


def load(path):
    with Path(path).open("rb") as file:
        return pickle.load(file)


def cases(setting):
    if setting == "Native":
        _, _, y, x = load(ROOT / "data/dataset_nv1.pkl")
        rows = load(RV / "win_meta.pkl")
        assert len(rows) == len(x) and all(i == r["win"] for i, r in enumerate(rows))
        return x[..., 0], y[..., 0], np.array([r["rec"] for r in rows]), np.array([r["a"] for r in rows]), [(16, 16 + r["L"]) for r in rows], [(i, r["beat"]) for i, r in enumerate(rows) if r["beat"] is not None]
    rows = load(ROOT / "results/step1/outputs_test.pkl")
    return np.stack([r["x"] for r in rows]), np.stack([r["y"] for r in rows]), np.array([r["rec"] for r in rows]), np.array([r["level"] for r in rows]), [(0, len(r["x"])) for r in rows], [(i,b) for i,r in enumerate(rows) for b in r["beats"]]


def nseeds(name):
    return [1] if name == "DeScoD-ECG" or name in CLASSIC else rv.SEEDS


def archived(name, seed, setting):
    suffix = "win" if setting == "Native" else "cont"
    if name == "Noisy":
        return cases(setting)[1]
    if name in CLASSIC:
        return np.load(PRED / "classic.npz")[f"{name}|{suffix}"]
    return np.load(PRED / f"{rv.ptag(name)}_s{seed}.npz")[suffix]


def save_npz(path, **data):
    temp = path.with_suffix(".part")
    with temp.open("wb") as stream:
        np.savez(stream, **data)
    temp.replace(path)
