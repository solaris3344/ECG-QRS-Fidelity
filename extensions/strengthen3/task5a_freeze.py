"""Freeze the wander threshold of the 5a sensitivity analysis from the two PTB-XL cohorts (clean references only)."""
import json
from classical3 import *  # noqa: F403
import stage1_ptbxl as old
from measure_ptb import KEEP, cohort_for, extract_peaks


def severity(x, peaks):
    """x: (leads, T). Median over leads of ptp(0.5 Hz low-passed reference) / ptp(median beat)."""
    ix = peaks[:, None] + np.arange(-rv.C2_PRE, rv.C2_POST + 1)
    iso = ix[:, 0, None] + np.arange(-round(.02 * FS), 0)
    beat = np.median(x[:, ix] - x[:, iso].mean(-1)[..., None], axis=1)
    return float(np.median(np.ptp(lowpass(x, .5), axis=-1) / np.maximum(np.ptp(beat, axis=-1), 1e-6)))


if __name__ == "__main__":
    sys.path.insert(0, str(old.WORK / "deps"))
    import neurokit2 as nk
    s = []
    for label in ("LVH", "Non-LVH"):
        c = cohort_for(label).set_index("ecg_id")
        for lo in range(0, len(c), 60):
            for i in load(WORK / f"ptb_{label}_{lo:04d}.pkl"):
                x = old.read_signal(c.loc[i, "filename_hr"])
                s.append(severity(x[KEEP], extract_peaks(x, nk)[1]))
    out = dict(n=len(s), threshold_95th=float(np.quantile(s, .95)), median=float(np.median(s)))
    (HERE / "task5a_frozen_threshold.json").write_text(json.dumps(out, indent=1))
    print(out)
