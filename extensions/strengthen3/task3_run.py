"""Addendum 3: gain relative to the recorded beat; validation on synthetic wander, then natural wander."""
import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor

from classical3 import *  # noqa: F403
import pandas as pd  # noqa: E402
import stage1_ptbxl as old  # noqa: E402
from drift_labels import LEADS, parse  # noqa: E402
from experiment_common import spec_arrays  # noqa: E402
from measure_ptb import cohort_for, extract_peaks  # noqa: E402
from task12_ptb import BASELINE_OFFSETS, LENGTH, LEVELS, SPECTRAL_OFFSETS, make_noise, phase  # noqa: E402

assert tuple(old.LEADS) == LEADS
D_MS = json.loads((HERE / "task2b_selection.json").read_text(encoding="utf-8"))["spline_d_ms"]
FC = {m: s["selected_fc"] for m, s in json.loads((HERE / "task2_selection.json").read_text(encoding="utf-8"))["selection"].items()}
FIELDS = ["baseline_drift", "static_noise", "burst_noise", "electrodes_problems"]
F_SEG = np.fft.rfftfreq(LENGTH, 1 / FS)


def record_sets():
    db = pd.read_csv(ROOT / "data/ptb-xl/ptbxl_database.csv").sort_values("ecg_id")
    q = db[FIELDS].fillna("").apply(lambda s: s.str.strip())
    real = db[q.baseline_drift.ne("") & q[FIELDS[1:]].eq("").all(axis=1)].copy()
    lvh, non = (set(cohort_for(c).patient_id) for c in ("LVH", "Non-LVH"))
    real["in_lvh"], real["in_non_lvh"] = real.patient_id.isin(lvh), real.patient_id.isin(non)
    real["leads"] = real.baseline_drift.map(parse)
    drift_patients = set(db[q.baseline_drift.ne("")].patient_id)
    pool = db[q.eq("").all(axis=1) & ~db.patient_id.isin(lvh | non | drift_patients)].drop_duplicates("patient_id")
    ix = np.random.default_rng(1).choice(len(pool), 200, replace=False)
    return real.set_index("ecg_id"), pool.iloc[np.sort(ix)].set_index("ecg_id")


def line_corrected(x, peaks):
    """x: (..., leads, T) -> (..., leads, beats, samples), straight line through both edges removed."""
    ix = peaks[:, None] + SPECTRAL_OFFSETS
    n = len(BASELINE_OFFSETS)
    pre = x[..., ix[:, 0, None] + BASELINE_OFFSETS].mean(-1)
    post = x[..., ix[:, -1, None] + np.arange(1, n + 1)].mean(-1)
    tp, tq = -(n + 1) / 2, ix.shape[1] - 1 + (n + 1) / 2
    t = np.arange(ix.shape[1])
    return x[..., ix] - pre[..., None] - (post - pre)[..., None] * (t - tp) / (tq - tp)


def lead_gain(ref, out):
    e = (ref * ref).sum(-1)
    return np.median(((ref * out).sum(-1) / np.where(e > 0, e, np.nan)).mean(0), axis=-1)


def evaluate(i, recorded, peaks, raw, clean=None):
    r = aipw.detect_r_peaks(recorded[1], FS)
    out = {("Recorded", "Recorded"): recorded[None]}
    out.update({k: v[None] for k, v in classical_outputs(recorded, r, D_MS).items()})
    stack = np.stack([raw[m] for m in PTB_MODELS]).astype(float)
    locked = phase(recorded, stack, r)
    for j, m in enumerate(PTB_MODELS):
        n = LABEL.get(m, m)
        out[n, "Raw"], out[n, "Phase-locked"] = stack[j], locked[j]
        out[n, "Inverse"] = corrected(stack[j], FILTER["methods"][m]["selected"]["coeff"])
        out[n, "x_lp"] = x_lp(recorded[None], stack[j], FC[m])
    ref = line_corrected(recorded, peaks)
    ref_clean = line_corrected(clean, peaks) if clean is not None else None
    win = peaks[:, None] + SPECTRAL_OFFSETS
    rows = {}
    for key, x in out.items():
        y = line_corrected(x, peaks)
        cross, den, _ = spec_arrays(recorded[:, win][None], x[:, :, win])
        s = abs(np.fft.rfft(x, axis=-1)) ** 2
        s[..., 1:-1] *= 2
        low = s[..., F_SEG < .5] / LENGTH ** 2
        rows[key] = dict(k_raw=lead_gain(ref, y), cross=cross.mean(0).sum(1), ref=den[0].sum(1),
                         low=low.sum(-1).mean(0), low_no_dc=low[..., 1:].sum(-1).mean(0))
        if clean is not None:
            rows[key]["k_clean"] = lead_gain(ref_clean, y)
    beat = np.median(recorded[:, win] - recorded[:, win[:, 0, None] + BASELINE_OFFSETS].mean(-1)[..., None], axis=1)
    severity = np.ptp(lowpass(recorded, .5), axis=-1) / np.maximum(np.ptp(beat, axis=-1), 1e-6)
    return i, dict(rows=rows, severity=severity, beats=len(peaks))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("set", choices=["synthetic", "natural"])
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    opt = ap.parse_args()
    sys.path.insert(0, str(old.WORK / "deps"))
    import neurokit2 as nk
    real, synth = record_sets()
    cohort = synth if opt.set == "synthetic" else real
    models = {m: [rv.load_model(m, s) for s in rv.SEEDS] for m in PTB_MODELS}
    noise = old.pilot.noise_halves()["test"]
    ids, t0 = list(cohort.index), time.perf_counter()
    with ProcessPoolExecutor(2) as pool:
        for lo in range(0, len(ids), 50):
            target = WORK / f"t3_{opt.set}_{lo:04d}.pkl"
            if (lo // 50) % opt.shards != opt.shard or target.exists():
                continue
            jobs, excluded = [], []
            for b in range(lo, min(lo + 50, len(ids)), 10):
                block = []
                for i in ids[b:min(b + 10, lo + 50)]:
                    x = old.read_signal(cohort.loc[i, "filename_hr"])
                    if x is None:
                        excluded.append((i, "non-finite signal"))
                        continue
                    r, peaks = extract_peaks(x, nk)
                    peaks = peaks[peaks + rv.C2_POST + len(BASELINE_OFFSETS) < LENGTH]
                    if len(peaks) < 3:
                        excluded.append((i, "fewer than three usable beats"))
                        continue
                    block += [(i, a, x, peaks, y) for a, (y, _) in zip(LEVELS, make_noise(x, i, noise))] \
                        if opt.set == "synthetic" else [(i, None, None, peaks, x)]
                if not block:
                    continue
                sig = np.concatenate([b_[4] for b_ in block])
                pred = {m: np.stack([old.batch_ola(k, sig) for k in g]) for m, g in models.items()}
                for j, (i, a, clean, peaks, y) in enumerate(block):
                    jobs.append((a, pool.submit(evaluate, i, y, peaks, {m: p[:, 12 * j:12 * j + 12] for m, p in pred.items()}, clean)))
            result = {}
            for a, f in jobs:
                i, d = f.result()
                result[i if a is None else (i, a)] = d
            save(target, (result, excluded))
            print(opt.set, lo, len(result), len(excluded), round((time.perf_counter() - t0) / 60, 1), "min", flush=True)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
