"""Protocol 5a inference. `--self-test` runs 40 PTB-XL ECGs through this code and compares them with the archived 2b values."""
import argparse
import json
import time
import zlib
from concurrent.futures import ProcessPoolExecutor

from classical3 import *  # noqa: F403
import stage1_ptbxl as old  # noqa: E402
from measure_ptb import KEEP, cohort_for, extract_peaks, measures  # noqa: E402
from task12_ptb import make_noise, outcomes  # noqa: E402

LEVELS = (.5, 1.)
DATA = ROOT / "data/external/challenge2021"
D_MS = json.loads((HERE / "task2b_selection.json").read_text(encoding="utf-8"))["spline_d_ms"]


def read_external(stem):
    """Same steps as stage1_ptbxl.read_signal. Returns the signal or the reason for exclusion."""
    import wfdb
    r = wfdb.rdrecord(str(DATA / stem), physical=True)
    if r.fs != 500 or r.sig_len != 5000:
        return f"not 500 Hz and 5000 samples"
    names = [str(n).upper() for n in r.sig_name]
    if sorted(names) != sorted(old.LEADS):
        return "lead set incomplete"
    unit = {"mv": 1., "uv": 1e-3, "µv": 1e-3, "v": 1e3}
    order = [names.index(n) for n in old.LEADS]
    x = r.p_signal[:, order] * [unit[r.units[i].lower()] for i in order]
    if not np.isfinite(x).all():
        return "non-finite signal"
    x = old.resample_poly(x, 18, 25, axis=0)
    return (x - np.median(x, axis=0)).T


def evaluate(i, clean, peaks, noises, raw):
    rows = {}
    for a, noisy in noises.items():
        r = aipw.detect_r_peaks(noisy[1], FS)
        cls = classical_outputs(noisy, r, D_MS, lp=(1.,))
        out = {("Noisy", "Noisy"): noisy[None], ("FIR 0.67 Hz", "plain"): cls["FIR 0.67 Hz", "plain"][None],
               ("Median", "LP1"): cls["Median", "LP1"][None]}
        for m in PTB_MODELS:
            x, n = raw[a][m].astype(float), LABEL.get(m, m)
            out[n, "Raw"], out[n, "LP1"] = x, x_lp(noisy[None], x, 1.)
            if n == "DeepFilter":
                out[n, "LP2"] = x_lp(noisy[None], x, 2.)
        row = {}
        for key, x in out.items():
            o, spec = outcomes(clean, x, peaks)
            row[key] = dict(voltage=np.mean([measures(p, peaks) for p in x], axis=0), st=o["st_error_mv"], k=o["k_mean"], spec=spec)
        rows[a] = dict(methods=row, reference=measures(clean, peaks))
    return i, rows


def blocks(items, size):
    for lo in range(0, len(items), size):
        yield items[lo:lo + size]


def process(items, models, noise, pool, batch=10):
    """items: (id, clean 10 leads, peaks, integer seed)."""
    jobs = []
    for block in blocks(items, batch):
        cases_ = [(i, x, pk, {a: y for a, (y, _) in zip(LEVELS, make_noise(x, seed, noise))}) for i, x, pk, seed in block]
        sig = np.concatenate([y for c in cases_ for y in c[3].values()])
        pred = {m: np.stack([old.batch_ola(k, sig) for k in g]) for m, g in models.items()}
        L, n = len(KEEP), len(LEVELS)
        for j, (i, x, pk, noises) in enumerate(cases_):
            raw = {a: {m: p[:, (j * n + l) * L:(j * n + l + 1) * L] for m, p in pred.items()} for l, a in enumerate(LEVELS)}
            jobs.append(pool.submit(evaluate, i, x, pk, noises, raw))
    return dict(f.result() for f in jobs)


def self_test(models, noise, pool, nk):
    c = cohort_for("LVH").set_index("ecg_id")
    want = load(WORK / "ptb2b_LVH_0000.pkl")
    task1 = load(WORK / "ptb_LVH_0000.pkl")
    ids = list(task1)[:40]
    items = []
    for i in ids:
        x = old.read_signal(c.loc[i, "filename_hr"])
        items.append((i, x[KEEP], extract_peaks(x, nk)[1], i))
    got = process(items, models, noise, pool)
    worst = 0.
    for i in ids:
        for a in LEVELS:
            for key, g in got[i][a]["methods"].items():
                w = want[i][a]["methods"][key]
                np.testing.assert_allclose(g["voltage"], w["voltage"], atol=5e-5, rtol=2e-5)
                np.testing.assert_allclose(g["st"], w["st"].mean(), atol=5e-5, rtol=2e-4)
                worst = max(worst, float(abs(g["voltage"] - w["voltage"]).max()))
            for n in ("Vanilla L", "Vanilla NL", "LANL", "DeepFilter"):
                s, t = got[i][a]["methods"][n, "Raw"]["spec"], task1[i][a]["wave"][n, "Uncorrected"][1]
                np.testing.assert_allclose(abs(s[0]), abs(t[0]), rtol=1e-3, atol=1e-3 * float(t[1].max()))
    print("SELF-TEST OK:", len(ids), "ECGs, largest voltage difference", worst, "mV", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    opt = ap.parse_args()
    sys.path.insert(0, str(old.WORK / "deps"))
    import neurokit2 as nk
    models = {m: [rv.load_model(m, s) for s in rv.SEEDS] for m in PTB_MODELS}
    noise = old.pilot.noise_halves()["test"]
    with ProcessPoolExecutor(2) as pool:
        if opt.self_test:
            return self_test(models, noise, pool, nk)
        import pandas as pd
        recs = pd.read_csv(TABLES / "task5a_records.csv")
        recs = list(recs[recs.included].record)
        t0 = time.perf_counter()
        for b, group in enumerate(blocks(recs, 60)):
            target = WORK / f"ext_{b:03d}.pkl"
            if b % opt.shards != opt.shard or target.exists():
                continue
            items = []
            for stem in group:
                x = read_external(stem)
                items.append((stem, x[KEEP], extract_peaks(x, nk)[1], zlib.crc32(stem.split("/")[-1].encode())))
            save(target, process(items, models, noise, pool))
            print("block", b, len(group), round((time.perf_counter() - t0) / 60, 1), "min", flush=True)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
