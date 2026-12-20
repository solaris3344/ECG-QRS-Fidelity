"""Task 0: recompute selected manuscript numbers from record-level archives (no training, no new inference).

PTB-XL: Cornell total disagreement in the LVH-statement cohort at a = 0.5, recomputed from the archived
per-record voltage measurements (results/strengthen2/work/ptb_LVH_*.pkl for uncorrected, global inverse
and FIR; BW_QRS_Final_Enhancement/Work/ptb_new_LVH_*.pkl for scalar and phase-locked outputs).
QT: mean residual baseline-band MSE below 0.5 Hz over the 108 continuous test instances, recomputed from the
archived continuous predictions (results/robust_v2/pred) with the manuscript metric code.
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("KERAS_BACKEND", "torch")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FINAL = ROOT.parent / "BW_QRS_Final_Enhancement"
sys.path[:0] = [str(FINAL / "Scripts"), str(ROOT / "results/strengthen2"), str(ROOT / "results/strengthen"),
                str(ROOT / "src")]

import numpy as np
import pandas as pd

from common import FILTER, archived, cases, load, rv  # noqa: E402
from measure_ptb import cohort_for  # noqa: E402
import qt_metrics  # noqa: E402

EXPECTED = {  # manuscript values, percent or mV^2, with the number of reported decimals
    "PTB LVH a=0.5 Cornell D, DeepFilter uncorrected (%)": (14.59, 2),
    "PTB LVH a=0.5 Cornell D, DeepFilter scalar (%)": (11.40, 2),
    "PTB LVH a=0.5 Cornell D, DeepFilter inverse global (%)": (10.52, 2),
    "PTB LVH a=0.5 Cornell D, zero-phase FIR (%)": (1.16, 2),
    "PTB LVH a=0.5 Cornell D, DeepFilter phase-locked (%)": (1.40, 2),
    "QT continuous MSE <0.5 Hz, DeepFilter (mV^2)": (0.00288, 5),
    "QT continuous MSE <0.5 Hz, zero-phase FIR (mV^2)": (0.00421, 5),
}


def cornell_positive(v, sex):
    return v[:, 1] > np.where(sex == 0, 2.8, 2.0)


def ptb_numbers():
    meta = cohort_for("LVH").set_index("ecg_id")
    old, new = {}, {}
    for start in range(0, len(meta), 60):
        done, _, _ = load(ROOT / "results/strengthen2/work" / f"ptb_LVH_{start:04d}.pkl")
        old.update(dict(done))
        new.update(load(FINAL / "Work" / f"ptb_new_LVH_{start:04d}.pkl"))
    ids = sorted(old)
    assert len(ids) == 1720 and set(new) == set(ids)
    sex = meta.loc[ids, "sex"].to_numpy()
    valid = np.isin(sex, [0, 1])
    level = 0.5

    def volt_old(key):
        return np.stack([old[i][level][1][key][0] for i in ids])

    def volt_new(key):
        return np.stack([new[i][level]["voltage"][key] for i in ids])

    ref = volt_old(("Clean reference", "Uncorrected"))
    arms = {
        "DeepFilter uncorrected": volt_old(("Multibranch LANLD", "Uncorrected")),
        "DeepFilter scalar": volt_new(("Multibranch LANLD", "Scalar")),
        "DeepFilter inverse global": volt_old(("Multibranch LANLD", "Global")),
        "zero-phase FIR": volt_old(("Zero-phase FIR (0.67 Hz)", "Uncorrected")),
        "DeepFilter phase-locked": volt_new(("Multibranch LANLD", "Phase-locked")),
    }
    # the new archive must reproduce the old voltages for the shared arms
    np.testing.assert_allclose(volt_new(("Multibranch LANLD", "Uncorrected")), arms["DeepFilter uncorrected"],
                               atol=5e-5, rtol=2e-5)
    out = {}
    r = cornell_positive(ref[valid], sex[valid])
    for name, v in arms.items():
        p = cornell_positive(v[valid], sex[valid])
        out[f"PTB LVH a=0.5 Cornell D, {name} (%)"] = dict(
            value=100 * float(np.mean(p != r)), n=int(valid.sum()), disagreements=int(np.sum(p != r)),
            pos_to_neg=int(np.sum(r & ~p)), neg_to_pos=int(np.sum(~r & p)), reference_positive=int(r.sum()))
    return out


def qt_numbers():
    clean, noisy, records, levels, supports, beats = cases("Continuous")
    assert len(clean) == 108
    out = {}
    for label, name in (("DeepFilter", "Multibranch LANLD"), ("zero-phase FIR", rv.CLASSIC[2])):
        seeds = [1] if name in rv.CLASSIC else rv.SEEDS
        per_seed = [qt_metrics.waveform(archived(name, s, "Continuous"), clean, supports, beats, spectral=False)[1]
                    for s in seeds]
        seg = np.mean(per_seed, axis=0)
        column = qt_metrics.SEGMENTS.index("baseline_band_mse")
        out[f"QT continuous MSE <0.5 Hz, {label} (mV^2)"] = dict(value=float(np.mean(seg[:, column])),
                                                                 n_instances=len(clean), seeds=len(seeds))
    return out


def main():
    found = {**ptb_numbers(), **qt_numbers()}
    rows, ok = [], True
    for key, (expected, decimals) in EXPECTED.items():
        value = found[key]["value"]
        match = round(value, decimals) == round(expected, decimals)
        ok &= match
        rows.append(dict(quantity=key, manuscript=expected, recomputed=value,
                         recomputed_rounded=round(value, decimals), match=match,
                         **{k: v for k, v in found[key].items() if k != "value"}))
    table = pd.DataFrame(rows)
    (HERE / "tables").mkdir(exist_ok=True)
    table.to_csv(HERE / "tables" / "task0_reproduction.csv", index=False)
    (HERE / "task0_reproduction.json").write_text(json.dumps({"all_match": bool(ok), "rows": rows}, indent=1),
                                                  encoding="utf-8")
    print(table.to_string())
    print("ALL MATCH" if ok else "MISMATCH: STOP")


if __name__ == "__main__":
    main()
