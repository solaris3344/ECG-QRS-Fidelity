"""Tasks 1 and 2, PTB-XL test: FIR versus four transfer models at a = 0.5, 1.0, 1.5, 2.0.

Per ECG and level it stores seed-averaged voltages and waveform outcomes for the clean reference, noisy input,
zero-phase FIR, and for each model the uncorrected output, global inverse correction, phase-locked
post-processing and x_lp. Results are cached in work/ptb_<cohort>_<start>.pkl (60 ECGs per file).
"""
import argparse
import json
import time
from concurrent.futures import ThreadPoolExecutor

from s3common import *  # noqa: F403
from scipy.signal import butter, sosfiltfilt  # noqa: E402
import stage1_ptbxl as old  # noqa: E402
from measure_ptb import KEEP, LABELS, cohort_for, extract_peaks, measures  # noqa: E402
from experiment_common import spec_arrays  # noqa: E402

LEVELS = (0.5, 1.0, 1.5, 2.0)
LENGTH = 3600
SELECTION = json.loads((HERE / "task2_selection.json").read_text(encoding="utf-8"))["selection"]
SPECTRAL_OFFSETS = np.arange(-rv.C2_PRE, rv.C2_POST + 1)
BASELINE_OFFSETS = np.arange(-round(.02 * FS), 0)
ST_INDEX = rv.C2_POST + round(.06 * FS)
LEAD_II, LEAD_V5 = LABELS.index("II"), LABELS.index("V5")
FREQ = np.fft.rfftfreq(LENGTH, 1 / FS)


def make_noise(x, ecg_id, noise):
    """stage1_ptbxl.make_noise with the level list extended; the first two draws are the archived ones."""
    generator = np.random.default_rng(np.random.SeedSequence([old.COHORT_SEED, ecg_id]))
    result = []
    for level in LEVELS:
        offset = int(generator.integers(len(noise) - x.shape[-1]))
        segment = noise[offset:offset + x.shape[-1]]
        result.append((x + level * np.ptp(x, axis=1)[:, None] * segment / np.ptp(segment), offset))
    return result


def phase(noisy, stack, noisy_r):
    S, E, _, _ = aipw.build_operators(noisy_r, LENGTH, FS)
    matrix = (noisy - stack).reshape(-1, LENGTH).T
    smooth = aipw.solve_fast(LENGTH, aipw.lam_from_cutoff(rv.FC, FS), rv.MU, rv.GAM, S, E, matrix)
    return noisy - smooth.T.reshape(stack.shape)


def outcomes(clean, pred, peaks):
    """pred: (seeds, leads, T). Returns seed-averaged scalar outcomes and lead II spectra."""
    lead = [LEAD_II, LEAD_V5]
    ix = peaks[:, None] + SPECTRAL_OFFSETS
    iso = ix[:, 0, None] + BASELINE_OFFSETS
    xs = clean[lead][:, ix]
    ys = pred[:, lead][:, :, ix]
    x = xs - clean[lead][:, iso].mean(axis=-1, keepdims=True)
    y = ys - pred[:, lead][:, :, iso].mean(axis=-1, keepdims=True)
    en = (x * x).sum(-1)
    k = (x * y).sum(-1) / np.where(en > 0, en, np.nan)
    valid_st = peaks + ST_INDEX < LENGTH - 1
    if valid_st.any():
        st_idx = peaks[valid_st, None] + ST_INDEX + np.arange(-1, 2)
        rel = pred[:, lead][:, :, st_idx].mean(-1) - clean[lead][:, st_idx].mean(-1)
        rel = rel - (pred[:, lead][:, :, iso].mean(-1) - clean[lead][:, iso].mean(-1))[:, :, valid_st]
        st = float(np.mean(abs(rel)))
    else:
        st = np.nan
    error = pred - clean[None]
    spec = abs(np.fft.rfft(error, axis=-1)) ** 2
    spec[..., 1:-1] *= 2
    baseline = float((spec[..., FREQ < .5].sum(-1) / LENGTH ** 2).mean())
    cross, ref, power = spec_arrays(xs[0][None], ys[:, 0])  # lead II
    return dict(abs_1_minus_k=float(np.nanmean(abs(1 - k))), k_mean=float(np.nanmean(k)), st_error_mv=st,
                baseline_mse=baseline), (cross.mean(axis=0).sum(axis=0), ref[0].sum(axis=0),
                                         power.mean(axis=0).sum(axis=0))


def evaluate_record(payload):
    (ecg_id, clean, peaks, noises), batched = payload
    rows = {}
    for li, (level, (noisy, offset)) in enumerate(zip(LEVELS, noises)):
        bases = batched[li]
        noisy_r = aipw.detect_r_peaks(noisy[LEAD_II], FS)
        phased = phase(noisy, np.stack(bases), noisy_r)
        out = {("Clean", "Clean"): clean[None], ("Noisy", "Noisy"): noisy[None],
               ("FIR", "FIR"): np.stack([rv.fir067(lead) for lead in noisy])[None]}
        for number, (model, base) in enumerate(zip(PTB_MODELS, bases)):
            name = LABEL.get(model, model)
            out[name, "Uncorrected"] = base
            out[name, "Inverse"] = corrected(base, FILTER["methods"][model]["selected"]["coeff"])
            out[name, "Phase-locked"] = phased[number]
            fc = SELECTION[model]["selected_fc"]
            if fc is not None:
                out[name, "x_lp"] = x_lp(noisy[None], base, fc)
        voltage = {key: np.mean([measures(p, peaks) for p in value], axis=0) for key, value in out.items()}
        wave = {key: outcomes(clean, value, peaks) for key, value in out.items()}
        rows[level] = dict(voltage=voltage, wave=wave, offset=offset)
    return ecg_id, rows


def run(label, limit=None):
    sys.path.insert(0, str(old.WORK / "deps"))
    import neurokit2 as nk
    models = {m: [rv.load_model(m, s) for s in rv.SEEDS] for m in PTB_MODELS}
    noise = old.pilot.noise_halves()["test"]
    cohort = cohort_for(label).set_index("ecg_id")
    pool = ThreadPoolExecutor(max_workers=4)
    total = time.perf_counter()
    for start in range(0, len(cohort), 60):
        target = WORK / f"ptb_{label}_{start:04d}.pkl"
        if target.exists() and limit is None:
            continue
        tick = time.perf_counter()
        archive, _, _ = load(ROOT / "results/strengthen2/work" / f"ptb_{label}_{start:04d}.pkl")
        ids = [i for i, _ in archive][:limit] if limit else [i for i, _ in archive]
        expected = dict(archive)
        result = {}
        for offset in range(0, len(ids), 10):
            block = []
            for i in ids[offset:offset + 10]:
                x = old.read_signal(cohort.loc[i, "filename_hr"])
                _, peaks = extract_peaks(x, nk)
                x = x[KEEP]
                noises = make_noise(x, i, noise)
                for a, (_, off) in zip(LEVELS[:2], noises[:2]):
                    if off != expected[i][a][0]:
                        raise SystemExit(f"STOP: noise offset differs from archive for ECG {i}, a = {a}")
                block.append((i, x, peaks, noises))
            signals = np.concatenate([noisy for _, _, _, cs in block for noisy, _ in cs])
            predicted = {m: np.stack([old.batch_ola(model, signals) for model in group]) for m, group in models.items()}
            batch = []
            for j, item in enumerate(block):
                idx = [(j * len(LEVELS) + lv) * len(KEEP) for lv in range(len(LEVELS))]
                batch.append((item, [[predicted[m][:, i:i + len(KEEP)] for m in PTB_MODELS] for i in idx]))
            result.update(dict(pool.map(evaluate_record, batch)))
        # archived voltages must be reproduced for a = 0.5 and 1.0
        for i, data in result.items():
            for a in LEVELS[:2]:
                for (name, variant), (arch_volt, _) in expected[i][a][1].items():
                    key = {"Clean reference": ("Clean", "Clean"), "Zero-phase FIR (0.67 Hz)": ("FIR", "FIR")}.get(
                        name, (LABEL.get(name, name), "Inverse" if variant == "Global" else variant))
                    np.testing.assert_allclose(data[a]["voltage"][key], arch_volt, atol=5e-5, rtol=2e-5)
        if limit:
            elapsed = time.perf_counter() - tick
            print(f"{label}: {len(result)} ECGs in {elapsed:.1f} s ({elapsed / len(result):.2f} s per ECG)", flush=True)
            return elapsed / len(result)
        save(target, result)
        print(label, start, len(result), round(time.perf_counter() - tick, 1), "s",
              round((time.perf_counter() - total) / 60, 1), "min total", flush=True)
    print(label, "done", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cohort", choices=["LVH", "Non-LVH"])
    parser.add_argument("--time", type=int, default=None, help="time this many ECGs of the first block only")
    opt = parser.parse_args()
    run(opt.cohort, opt.time)
