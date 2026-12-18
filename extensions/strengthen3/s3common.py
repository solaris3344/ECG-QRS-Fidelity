"""Shared helpers for strengthen3 (imports the manuscript analysis code; nothing here changes it)."""
import os
import pickle
import sys
from pathlib import Path

os.environ.setdefault("KERAS_BACKEND", "torch")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FINAL = ROOT.parent / "BW_QRS_Final_Enhancement"
WORK = HERE / "work"
TABLES = HERE / "tables"
FIGS = HERE / "figs"
for d in (WORK, TABLES, FIGS):
    d.mkdir(exist_ok=True)
sys.path[:0] = [str(FINAL / "Scripts"), str(ROOT / "results/strengthen2"), str(ROOT / "results/strengthen"),
                str(ROOT / "src")]

import numpy as np  # noqa: E402
from scipy.signal import fftconvolve, firwin  # noqa: E402

import common  # noqa: E402  (BW_QRS_Final_Enhancement/Scripts/common.py)
from common import FILTER, archived, cases, load, rv  # noqa: E402,F401
import qt_metrics  # noqa: E402,F401
import pilot  # noqa: E402,F401
import aipw  # noqa: E402,F401
from experiment_common import corrected  # noqa: E402,F401

FS = rv.FS
FC_CANDIDATES = (0.67, 1.0, 1.5, 2.0, 3.0)
QT_MODELS = ["Vanilla L", "Vanilla NL", "Multibranch LANL", "Multibranch LANLD", "DeScoD-ECG"]
PTB_MODELS = QT_MODELS[:4]
FIR_NAME = rv.CLASSIC[2]
LABEL = {"Multibranch LANL": "LANL", "Multibranch LANLD": "DeepFilter"}
_LP = {}


def seeds_of(name):
    return [1] if name == "DeScoD-ECG" else rv.SEEDS


def lowpass(x, fc):
    """Zero-phase linear-phase low-pass FIR (1441 taps, Kaiser 3.4), centred, reflective padding, last axis."""
    if fc not in _LP:
        _LP[fc] = firwin(1441, fc, window=("kaiser", 3.4), fs=FS)
    h = _LP[fc]
    p = len(h) // 2
    x = np.asarray(x, float)
    pad = [(0, 0)] * (x.ndim - 1) + [(p, p)]
    shape = (1,) * (x.ndim - 1) + (-1,)
    return fftconvolve(np.pad(x, pad, mode="reflect"), h.reshape(shape), mode="valid", axes=-1)


def x_lp(noisy, pred, fc):
    return noisy - lowpass(noisy - pred, fc)


def model_for(name, seed):
    return rv.descod_predictor(seed) if name == "DeScoD-ECG" else rv.load_model(name, seed)


def release(model):
    del model
    import keras
    keras.backend.clear_session()
    try:
        import torch
        torch.cuda.empty_cache()
    except Exception:
        pass


def save(path, obj):
    tmp = Path(path).with_suffix(".part")
    with tmp.open("wb") as fp:
        pickle.dump(obj, fp, protocol=pickle.HIGHEST_PROTOCOL)
    tmp.replace(path)
