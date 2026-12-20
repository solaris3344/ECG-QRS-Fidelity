"""Addendum 6: phase-locked post-processing of the median-filter and FIR noise estimates (CPU only)."""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

from classical3 import *  # noqa: F403
import stage1_ptbxl as old  # noqa: E402
from measure_ptb import KEEP, cohort_for, extract_peaks, measures  # noqa: E402
from task12_ptb import LEVELS, make_noise, phase  # noqa: E402
from task2b_ptb import st_values  # noqa: E402

BASE = ("FIR 0.67 Hz", "Median")
_S = {}


def record(args):
    label, i, path, before = args
    if not _S:
        sys.path.insert(0, str(old.WORK / "deps"))
        import neurokit2
        _S.update(nk=neurokit2, noise=old.pilot.noise_halves()["test"])
    x = old.read_signal(path)
    _, peaks = extract_peaks(x, _S["nk"])
    x = x[KEEP]
    ref, out = st_values(x[None], peaks), {}
    signals = {0.: x, **{a: y for a, (y, _) in zip(LEVELS, make_noise(x, i, _S["noise"]))}}
    for a, y in signals.items():
        plain = np.stack([fir_hp(y, .67), median_hp(y)])
        for k, n in enumerate(BASE):
            v, s = measures(plain[k], peaks), abs(st_values(plain[k][None], peaks) - ref).mean((0, 2))
            np.testing.assert_allclose(v, before[a][n][0], atol=5e-5, rtol=2e-5, err_msg=f"{label} {i} {a} {n}")
            np.testing.assert_allclose(s, before[a][n][1], atol=5e-5, rtol=2e-4, err_msg=f"{label} {i} {a} {n}")
        locked = phase(y, plain[:, None], aipw.detect_r_peaks(y[1], FS))
        out[a] = {n: dict(voltage=measures(locked[k, 0], peaks), st=abs(st_values(locked[k], peaks) - ref).mean((0, 2))) for k, n in enumerate(BASE)}
    return i, out


def ptb(limit):
    with ProcessPoolExecutor(8) as pool:
        for label in ("LVH", "Non-LVH"):
            t, meta = time.time(), cohort_for(label).set_index("ecg_id")
            jobs = []
            for s in range(0, len(meta), 60):
                for i, r in load(WORK / f"ptb2b_{label}_{s:04d}.pkl").items():
                    jobs.append((label, i, meta.loc[i, "filename_hr"], {a: {n: (q["methods"][n, "plain"]["voltage"], q["methods"][n, "plain"]["st"]) for n in BASE} for a, q in r.items()}))
            jobs = jobs[:limit] if limit else jobs
            res = dict(pool.map(record, jobs, chunksize=10))
            print(label, len(res), "ECGs", round((time.time() - t) / 60, 2), "min", flush=True)
            if limit:
                return
            save(WORK / f"task6_{label}.pkl", res)


def qt():
    from task12_qt import base_cases, phase_locked
    data, results = base_cases(), {}
    half = np.flatnonzero(np.isclose(data["levels"], .5))
    old2b = load(WORK / "qt2b_draws.pkl")
    for a in (0., *LEVELS):
        c = load(WORK / f"qt_pred_{a:g}.pkl") if a else None
        rows = c["rows"] if a else half
        x, y = data["clean"][rows], c["noisy"] if a else data["clean"][half]
        peaks = c["peaks"] if a else [aipw.detect_r_peaks(v, FS) for v in y]
        remap = {r: j for j, r in enumerate(rows)}
        beats = [(remap[i], b) for i, b in data["beats"] if i in remap]
        cl = qt_metrics.Clusters(data["records"][rows])
        g = cl.ids[[i for i, _ in beats]]
        ref = np.array([pilot.st_value(x[i], b) for i, b in beats])
        err = lambda o: np.mean([[abs(pilot.st_value(p[i], b) - ref[k]) for k, (i, b) in enumerate(beats)] for p in o], axis=0)
        net = c["models"]["Multibranch LANLD"]["Phase-locked"] if a else [phase_locked(y, np.load(FINAL / "Work" / f"a1_Continuous_{rv.ptag('Multibranch LANLD')}_s{s}_0.npz")["prediction"], peaks) for s in rv.SEEDS]
        d = {"DeepFilter": cl.mean(err(net), g)}
        np.testing.assert_allclose(d["DeepFilter"], old2b[a]["DeepFilter", "Phase-locked"]["st"], rtol=1e-9)
        for n, plain in (("FIR 0.67 Hz", fir_hp(y, .67)), ("Median", median_hp(y))):
            np.testing.assert_allclose(cl.mean(err([plain]), g), old2b[a][n, "plain"]["st"], rtol=1e-9)
            d[n] = cl.mean(err([phase_locked(y, plain, peaks)]), g)
        results[a] = d
    save(WORK / "task6_qt.pkl", results)
    print("QT done; archived values reproduced", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int)
    opt = ap.parse_args()
    if not opt.limit:
        qt()
    ptb(opt.limit)
