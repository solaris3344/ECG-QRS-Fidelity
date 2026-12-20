"""Task 2 selection: choose fc for x_lp = y - LP_fc(y - x_hat) on the continuous QT development cases only."""
import json
import time

from s3common import *  # noqa: F403


def dev_data():
    rows = load(ROOT / "results/step1/outputs_dev.pkl")
    clean = np.stack([r["x"] for r in rows])
    noisy = np.stack([r["y"] for r in rows])
    records = np.array([r["rec"] for r in rows])
    supports = [(0, len(r["x"])) for r in rows]
    beats = [(i, b) for i, r in enumerate(rows) for b in r["beats"]]
    assert len(rows) == 63 and len(set(records)) == 7
    return clean, noisy, records, supports, beats


def dev_predictions(name, noisy):
    path = WORK / f"dev_pred_{rv.ptag(name)}.pkl"
    if path.exists():
        return load(path)
    out = {}
    for seed in seeds_of(name):
        start = time.perf_counter()
        model = model_for(name, seed)
        out[seed] = np.stack(rv.ola(model, noisy))
        release(model)
        print(name, seed, "dev OLA", round(time.perf_counter() - start, 1), "s", flush=True)
    save(path, out)
    return out


def main():
    clean, noisy, records, supports, beats = dev_data()
    k_col, st_col = qt_metrics.METRICS.index("k"), qt_metrics.METRICS.index("st_error_mv")
    rows, selection = [], {}
    for name in QT_MODELS:
        preds = dev_predictions(name, noisy)
        candidates = {"uncorrected": None, **{fc: fc for fc in FC_CANDIDATES}}
        per_model = []
        for label, fc in candidates.items():
            outs = [preds[s] if fc is None else x_lp(noisy, preds[s], fc) for s in preds]
            beat = np.mean([qt_metrics.waveform(o, clean, supports, beats, spectral=False)[0] for o in outs], axis=0)
            k = beat[:, k_col]
            row = dict(model=LABEL.get(name, name), candidate=label, n_beats=int(np.isfinite(k).sum()),
                       median_k=float(np.nanmedian(k)), mean_abs_1_minus_k=float(np.nanmean(abs(1 - k))),
                       mean_st_error_mv=float(np.nanmean(beat[:, st_col])))
            row["k_in_interval"] = bool(0.99 <= row["median_k"] <= 1.01) if fc is not None else None
            rows.append(row)
            if fc is not None:
                per_model.append((fc, row))
        eligible = [(fc, r) for fc, r in per_model if r["k_in_interval"]]
        if eligible:
            fc, r = min(eligible, key=lambda t: t[1]["mean_st_error_mv"])
            selection[name] = dict(selected_fc=fc, median_k=r["median_k"], mean_st_error_mv=r["mean_st_error_mv"],
                                   eligible=[e[0] for e in eligible])
        else:
            selection[name] = dict(selected_fc=None, eligible=[],
                                   note="no candidate with median k in [0.99, 1.01]; x_lp not evaluated on test")
        print(name, selection[name], flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(TABLES / "task2_dev_selection.csv", index=False)
    (HERE / "task2_selection.json").write_text(json.dumps(dict(
        rule="median k in [0.99, 1.01] on QT continuous development cases; lowest mean ST error among eligible",
        candidates=list(FC_CANDIDATES), development=dict(instances=63, records=7, beats=len(beats)),
        selection=selection), indent=1), encoding="utf-8")
    print(frame.to_string())


if __name__ == "__main__":
    import pandas as pd
    main()
