"""Addendum 2b on PTB-XL: classical comparators, distortion floor and low-frequency diagnostics."""
import argparse
import json
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

from classical3 import *  # noqa: F403
import stage1_ptbxl as old  # noqa: E402
from measure_ptb import KEEP, LABELS, cohort_for, extract_peaks, measures  # noqa: E402
from task12_ptb import (BASELINE_OFFSETS, LEAD_II, LEAD_V5, LENGTH, SPECTRAL_OFFSETS, ST_INDEX,  # noqa: E402
                        make_noise, phase)
from task12_ptb import LEVELS as NOISY_LEVELS  # noqa: E402

LEVELS = (0., *NOISY_LEVELS)
D_MS = json.loads((HERE / "task2b_selection.json").read_text(encoding="utf-8"))["spline_d_ms"]


def st_values(x, peaks):
    """x: (seeds, leads, T) -> ST proxy (seeds, 2 leads, valid beats). Same code for every method."""
    ok = peaks[peaks + ST_INDEX < LENGTH - 1]
    y = x[:, [LEAD_II, LEAD_V5]]
    st = y[:, :, ok[:, None] + ST_INDEX + np.arange(-1, 2)].mean(-1)
    return st - y[:, :, ok[:, None] - rv.C2_PRE + BASELINE_OFFSETS].mean(-1)


def gain(clean, x, peaks):
    ix = peaks[:, None] + SPECTRAL_OFFSETS
    iso = ix[:, 0, None] + BASELINE_OFFSETS
    c, y = clean[[LEAD_II, LEAD_V5]], x[:, [LEAD_II, LEAD_V5]]
    c = c[:, ix] - c[:, iso].mean(-1, keepdims=True)
    y = y[:, :, ix] - y[:, :, iso].mean(-1, keepdims=True)
    e = (c * c).sum(-1)
    return float(np.nanmedian((c * y).sum(-1) / np.where(e > 0, e, np.nan)))


def evaluate(ecg_id, clean, peaks, noises, raw):
    """raw: {level: {model: (seeds, leads, T)}}"""
    ref = st_values(clean[None], peaks)
    rows, st0 = {}, {}
    for a, noisy in noises.items():
        r = aipw.detect_r_peaks(noisy[LEAD_II], FS)
        out = {("Noisy", "Noisy"): noisy[None]}
        out.update({k: v[None] for k, v in classical_outputs(noisy, r, D_MS).items()})
        stack = np.stack([raw[a][m] for m in PTB_MODELS]).astype(float)
        locked = phase(noisy, stack, r)
        lf = {}
        for j, m in enumerate(PTB_MODELS):
            n = LABEL.get(m, m)
            out[n, "Raw"], out[n, "Phase-locked"] = stack[j], locked[j]
            for fc in LP_FC:
                out[n, f"LP{fc:g}"] = x_lp(noisy[None], stack[j], fc)
                e = lowpass(stack[j] - clean[None], fc)
                lf[n, fc] = e.std(-1).mean(0)
        row = {}
        for key, x in out.items():
            st = st_values(x, peaks)
            assert st.size == 0 or np.max(abs(st_values(x + 1., peaks) - st)) < 1e-9, key
            if a == 0:
                st0[key] = st
            row[key] = dict(st=abs(st - ref).mean((0, 2)) if st.size else np.full(2, np.nan),
                            st_wander=abs(st - st0[key]).mean((0, 2)) if st.size else np.full(2, np.nan),
                            k=gain(clean, x, peaks), voltage=np.mean([measures(p, peaks) for p in x], axis=0))
        rows[a] = dict(methods=row, lf=lf, reference=measures(clean, peaks))
    return ecg_id, rows


def check(i, rows, before):
    """Task 1/2 voltages and ST errors must be reproduced at a > 0."""
    for a in NOISY_LEVELS:
        pairs = [(("FIR", "FIR"), ("FIR 0.67 Hz", "plain")), (("Noisy", "Noisy"),) * 2]
        for m in PTB_MODELS:
            n = LABEL.get(m, m)
            fc = json.loads((HERE / "task2_selection.json").read_text())["selection"][m]["selected_fc"]
            pairs += [((n, "Uncorrected"), (n, "Raw")), ((n, "Phase-locked"),) * 2, ((n, "x_lp"), (n, f"LP{fc:g}"))]
        for k0, k1 in pairs:
            np.testing.assert_allclose(rows[a]["methods"][k1]["voltage"], before[i][a]["voltage"][k0], atol=5e-5, rtol=2e-5)
            np.testing.assert_allclose(rows[a]["methods"][k1]["st"].mean(), before[i][a]["wave"][k0][0]["st_error_mv"],
                                       atol=5e-5, rtol=2e-4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    opt = ap.parse_args()
    sys.path.insert(0, str(old.WORK / "deps"))
    import neurokit2 as nk
    models = {m: [rv.load_model(m, s) for s in rv.SEEDS] for m in PTB_MODELS}
    noise = old.pilot.noise_halves()["test"]
    t0 = time.perf_counter()
    with ProcessPoolExecutor(opt.workers) as pool:
        for label in ("LVH", "Non-LVH"):
            cohort = cohort_for(label).set_index("ecg_id")
            for start in range(0, len(cohort), 60):
                target = WORK / f"ptb2b_{label}_{start:04d}.pkl"
                if (start // 60) % opt.shards != opt.shard or (target.exists() and not opt.limit):
                    continue
                before = load(WORK / f"ptb_{label}_{start:04d}.pkl")
                ids = list(before)[:opt.limit]
                pending, result = set(), {}
                for lo in range(0, len(ids), 6):
                    block = []
                    for i in ids[lo:lo + 6]:
                        x = old.read_signal(cohort.loc[i, "filename_hr"])
                        _, peaks = extract_peaks(x, nk)
                        x = x[KEEP]
                        made = make_noise(x, i, noise)
                        assert all(o == before[i][a]["offset"] for a, (_, o) in zip(NOISY_LEVELS, made)), i
                        block.append((i, x, peaks, {0.: x.copy(), **{a: y for a, (y, _) in zip(NOISY_LEVELS, made)}}))
                    sig = np.concatenate([y for b in block for y in b[3].values()])
                    pred = {m: np.stack([old.batch_ola(k, sig) for k in g]) for m, g in models.items()}
                    for j, (i, x, peaks, noises) in enumerate(block):
                        raw = {a: {m: pred[m][:, (j * len(LEVELS) + l) * len(KEEP):(j * len(LEVELS) + l + 1) * len(KEEP)]
                                   for m in PTB_MODELS} for l, a in enumerate(LEVELS)}
                        pending.add(pool.submit(evaluate, i, x, peaks, noises, raw))
                    while len(pending) > 2 * opt.workers or (lo + 6 >= len(ids) and pending):
                        done, pending = wait(pending, return_when=FIRST_COMPLETED)
                        for f in done:
                            i, rows = f.result()
                            check(i, rows, before)
                            result[i] = rows
                print(label, start, len(result), round((time.perf_counter() - t0) / 60, 1), "min", flush=True)
                if opt.limit:
                    return
                save(target, result)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
