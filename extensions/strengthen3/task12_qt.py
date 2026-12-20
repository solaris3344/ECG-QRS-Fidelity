"""Tasks 1 and 2, QT continuous test: FIR versus deep models (uncorrected, inverse, phase-locked, x_lp).

Stage 'predict' builds the inputs and outputs for a = 0.2, 0.5, 1.0, 1.5, 2.0 and caches them in work/.
Stage 'stats' computes record-cluster bootstrap draws for every method and saves them for the report.
"""
import argparse
import json
import time

from s3common import *  # noqa: F403

LEVELS = (0.2, 0.5, 1.0, 1.5, 2.0)
ARCHIVED = (0.5, 1.0, 1.5)
SELECTION = json.loads((HERE / "task2_selection.json").read_text(encoding="utf-8"))["selection"]
VARIANTS = ("Uncorrected", "Inverse", "Phase-locked", "x_lp")


def base_cases():
    clean, noisy, records, levels, supports, beats = cases("Continuous")
    return dict(clean=clean, noisy=noisy, records=records, levels=levels, supports=supports, beats=beats)


def level_inputs(data, a):
    """Rows, clean, noisy for level a (archived instances, or the rescaled a = 0.5 realization)."""
    if a in ARCHIVED:
        rows = np.flatnonzero(np.isclose(data["levels"], a))
        return rows, data["clean"][rows], data["noisy"][rows]
    rows = np.flatnonzero(np.isclose(data["levels"], 0.5))
    clean = data["clean"][rows]
    noisy = clean + a * (data["noisy"][rows] - clean) / 0.5
    return rows, clean, noisy


def r_peaks_for(data, rows, noisy, a):
    if a in ARCHIVED:
        test = load(ROOT / "results/step1/outputs_test.pkl")
        return [test[i]["R"] for i in rows]
    return [aipw.detect_r_peaks(y, FS) for y in noisy]


def phase_locked(noisy, pred, peaks):
    return np.stack([aipw.aipw_correct(y, xh, FS, rv.FC, rv.MU, rv.GAM, r_peaks=r)[0]
                     for y, xh, r in zip(noisy, pred, peaks)])


def predict():
    data = base_cases()
    # a = 0.2 reuse check: the stored zero-phase FIR output must equal the FIR of the reconstructed input
    rows, clean, noisy02 = level_inputs(data, 0.2)
    stored = np.load(FINAL / "Work" / f"a1_Continuous_{FIR_NAME}_s1_0.2.npz")["prediction"]
    np.testing.assert_allclose(stored, np.stack([rv.fir067(y) for y in noisy02]), atol=1e-10)
    check = {}
    for a in LEVELS:
        path = WORK / f"qt_pred_{a:g}.pkl"
        if path.exists():
            continue
        start = time.perf_counter()
        rows, clean, noisy = level_inputs(data, a)
        out = {"rows": rows, "noisy": noisy, "FIR": np.stack([rv.fir067(y) for y in noisy]), "models": {}}
        peaks = r_peaks_for(data, rows, noisy, a)
        out["peaks"] = peaks
        for name in QT_MODELS:
            preds = {}
            for seed in seeds_of(name):
                if a in ARCHIVED:
                    preds[seed] = archived(name, seed, "Continuous")[rows]
                elif a == 0.2:
                    preds[seed] = np.load(FINAL / "Work" / f"a1_Continuous_{rv.ptag(name)}_s{seed}_0.2.npz")["prediction"]
                    if name == "Multibranch LANLD" and seed == 1:
                        model = model_for(name, seed)
                        fresh = np.stack(rv.ola(model, noisy))
                        release(model)
                        check["a0.2 DeepFilter s1 max abs diff, stored vs recomputed"] = float(abs(fresh - preds[seed]).max())
                        np.testing.assert_allclose(fresh, preds[seed], atol=1e-5)
                else:
                    model = model_for(name, seed)
                    preds[seed] = np.stack(rv.ola(model, noisy))
                    release(model)
            coeff = FILTER["methods"][name]["selected"]["coeff"]
            fc = SELECTION[name]["selected_fc"]
            out["models"][name] = {
                "Uncorrected": [preds[s] for s in preds],
                "Inverse": [corrected(preds[s], coeff) for s in preds],
                "Phase-locked": [phase_locked(noisy, preds[s], peaks) for s in preds],
                "x_lp": [x_lp(noisy, preds[s], fc) for s in preds] if fc is not None else None,
            }
            print(a, name, "done", round(time.perf_counter() - start, 1), "s", flush=True)
        save(path, out)
    (WORK / "qt_reuse_check.json").write_text(json.dumps(check, indent=1), encoding="utf-8")


def stats():
    data = base_cases()
    beat_cols = {m: qt_metrics.METRICS.index(m) for m in ("k", "abs_1_minus_k", "st_error_mv")}
    seg_col = qt_metrics.SEGMENTS.index("baseline_band_mse")
    F = qt_metrics.F
    band = (F >= 25) & (F < 40)
    results = {}
    for a in LEVELS:
        pred = load(WORK / f"qt_pred_{a:g}.pkl")
        rows = pred["rows"]
        clean = data["clean"][rows]
        records = data["records"][rows]
        remap = {r: j for j, r in enumerate(rows)}
        beats = [(remap[i], b) for i, b in data["beats"] if i in remap]
        supports = [(0, clean.shape[1])] * len(rows)
        cl = qt_metrics.Clusters(records)
        methods = {("Noisy", "Noisy"): [pred["noisy"]], ("FIR", "FIR"): [pred["FIR"]]}
        for name, variants in pred["models"].items():
            for variant, outs in variants.items():
                if outs is not None:
                    methods[(LABEL.get(name, name), variant)] = outs
        level = {}
        for key, outs in methods.items():
            obs = [qt_metrics.waveform(o, clean, supports, beats) for o in outs]
            beat = np.mean([r[0] for r in obs], axis=0)
            seg = np.mean([r[1] for r in obs], axis=0)
            ids, valid = obs[0][3:]
            groups = cl.ids[ids]
            draws = {m: cl.mean(beat[:, c], groups) for m, c in beat_cols.items() if m != "k"}
            draws["median_k"] = cl.median(beat[:, beat_cols["k"]], groups)
            draws["baseline_mse"] = cl.mean(seg[:, seg_col], cl.ids)
            spectral = tuple(np.mean([r[2][i] for r in obs], axis=0) for i in range(3))
            h, _ = cl.spectra(spectral, cl.ids[ids[valid]])
            draws["H_25_40"] = h[:, band].mean(axis=1)
            draws["band_loss_25_40"] = abs(1 - draws["H_25_40"])
            level[key] = draws
        results[a] = dict(draws=level, n_instances=len(rows), n_records=len(set(records)), n_beats=len(beats))
        print("stats", a, len(rows), len(beats), flush=True)
    save(WORK / "qt_draws.pkl", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["predict", "stats"])
    stage = parser.parse_args().stage
    {"predict": predict, "stats": stats}[stage]()
