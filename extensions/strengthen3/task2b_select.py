"""Addendum 2b selection on the QT development cases only."""
import json
import pandas as pd
from classical3 import *  # noqa: F403
from task2_select import dev_data


def main():
    clean, noisy, records, supports, beats = dev_data()
    np.testing.assert_allclose(fir_hp(noisy[:5], .67), [rv.fir067(y) for y in noisy[:5]], atol=1e-12)
    peaks = [aipw.detect_r_peaks(y, FS) for y in noisy]
    kc, sc = (qt_metrics.METRICS.index(m) for m in ("k", "st_error_mv"))

    def score(name, out):
        b = qt_metrics.waveform(out, clean, supports, beats, spectral=False)[0]
        k = float(np.nanmedian(b[:, kc]))
        return dict(method=name, median_k=k, mean_st_error_mv=float(np.nanmean(b[:, sc])), eligible=0.99 <= k <= 1.01,
                    **{f"st_a{a:g}": float(np.nanmean(b[lev == a, sc])) for a in (.5, 1., 1.5)})

    levels = np.array([r["level"] for r in load(ROOT / "results/step1/outputs_dev.pkl")])
    lev = levels[[i for i, _ in beats]]
    best = lambda rows: min((r for r in rows if r["eligible"]), key=lambda r: r["mean_st_error_mv"])
    spl = [score(f"Spline d={d}", np.vstack([spline_hp(y, r, d) for y, r in zip(noisy, peaks)])) for d in OFFSETS_MS]
    d = int(best(spl)["method"].split("=")[1])
    outs = [classical_outputs(y[None], r, d) for y, r in zip(noisy, peaks)]
    full = [score(f"{m} | {v}", np.vstack([o[m, v] for o in outs])) for m, v in outs[0]]
    plain = [r for r in full if r["method"].endswith("plain")]
    sel = dict(spline_d_ms=d, best_classical=best(plain)["method"], best_classical_with_lp=best(full)["method"])
    (HERE / "task2b_selection.json").write_text(json.dumps(sel, indent=1), encoding="utf-8")
    t = pd.DataFrame(spl + full)
    t.to_csv(TABLES / "task2b_dev_selection.csv", index=False)
    print(t.round(4).to_string())
    print(sel)


if __name__ == "__main__":
    main()
