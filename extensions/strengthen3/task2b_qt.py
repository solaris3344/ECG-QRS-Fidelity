"""Addendum 2b on the continuous QT test set. Uses cached model outputs (no inference)."""
import json
from classical3 import *  # noqa: F403
from task12_qt import base_cases, level_inputs, r_peaks_for, phase_locked, SELECTION

LEVELS = (0., .2, .5, 1., 1.5, 2.)
D_MS = json.loads((HERE / "task2b_selection.json").read_text(encoding="utf-8"))["spline_d_ms"]


def main():
    data = base_cases()
    r05 = np.flatnonzero(np.isclose(data["levels"], .5))
    results, st0 = {}, {}
    for a in LEVELS:
        if a == 0:
            rows, clean = r05, data["clean"][r05]
            noisy = clean.copy()
            peaks = [aipw.detect_r_peaks(y, FS) for y in noisy]
        else:
            rows, clean, noisy = level_inputs(data, a)
            peaks = r_peaks_for(data, rows, noisy, a)
        outs = {("Noisy", "Noisy"): [noisy]}
        per = [classical_outputs(y[None], r, D_MS) for y, r in zip(noisy, peaks)]
        outs.update({key: [np.vstack([p[key] for p in per])] for key in per[0]})
        cached = load(WORK / f"qt_pred_{a:g}.pkl") if a else None
        if a:
            np.testing.assert_allclose(cached["noisy"], noisy)
            np.testing.assert_allclose(cached["FIR"], outs["FIR 0.67 Hz", "plain"][0], atol=1e-10)
        for m in QT_MODELS:
            raw = cached["models"][m]["Uncorrected"] if a else [
                np.load(FINAL / "Work" / f"a1_Continuous_{rv.ptag(m)}_s{s}_0.npz")["prediction"] for s in seeds_of(m)]
            n = LABEL.get(m, m)
            outs[n, "Raw"] = raw
            outs[n, "Phase-locked"] = [phase_locked(noisy, p, peaks) for p in raw]
            for fc in LP_FC:
                outs[n, f"LP{fc:g}"] = [x_lp(noisy, p, fc) for p in raw]
            assert SELECTION[m]["selected_fc"] in LP_FC
        remap = {r: j for j, r in enumerate(rows)}
        beats = [(remap[i], b) for i, b in data["beats"] if i in remap]
        cl = qt_metrics.Clusters(data["records"][rows])
        g = cl.ids[[i for i, _ in beats]]
        ref = np.array([pilot.st_value(clean[i], b) for i, b in beats])
        sup = [(0, clean.shape[1])] * len(rows)
        kc = qt_metrics.METRICS.index("k")
        level = {}
        for key, o in outs.items():
            st = np.array([[pilot.st_value(p[i], b) for i, b in beats] for p in o])
            shifted = np.array([pilot.st_value(o[0][i] + 1., b) for i, b in beats])
            assert np.max(abs(shifted - st[0])) < 1e-9, key          # check 1: offset invariance
            if a == 0:
                st0[key] = st
            k = np.mean([qt_metrics.waveform(p, clean, sup, beats, spectral=False)[0][:, kc] for p in o], axis=0)
            level[key] = dict(st=cl.mean(abs(st - ref).mean(0), g), st_wander=cl.mean(abs(st - st0[key]).mean(0), g),
                              median_k=cl.median(k, g))
        if a == 0:
            assert level["Noisy", "Noisy"]["st"][0] == 0             # check 2
        results[a] = level
        print(a, {k: round(v["st"][0], 4) for k, v in level.items()}, flush=True)
    save(WORK / "qt2b_draws.pkl", results)


if __name__ == "__main__":
    main()
