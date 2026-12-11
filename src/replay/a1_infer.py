import argparse
from time import perf_counter

from common import *
from classical import fast_classic


def inputs(setting):
    clean, noisy, _, levels, _, _ = cases(setting)
    if setting == "Continuous":
        keep = levels == .5
        clean, noisy, levels = clean[keep], noisy[keep], levels[keep]
    noise = (noisy.astype(float) - clean) / levels[:, None]
    assert np.isfinite(noise).all() and np.min(np.ptp(noise, axis=1)) > 0
    return clean, noise


def run(name):
    kinds = ["Native"] + (["Continuous"] if name in CONT or name in CLASSIC else [])
    data = {kind: inputs(kind) for kind in kinds}
    for seed in nseeds(name):
        if name in CLASSIC:
            model = None
        elif name == "DeScoD-ECG":
            model = rv.descod_predictor(seed)
        else:
            model = rv.load_model(name, seed)
        for kind in kinds:
            clean, noise = data[kind]
            for a in LEVELS:
                path = WORK / f"a1_{kind}_{rv.ptag(name)}_s{seed}_{a:g}.npz"
                if path.exists():
                    continue
                start = perf_counter()
                x = clean if a == 0 else (clean + a * noise)
                if kind == "Continuous" and a == .5:
                    mask = cases(kind)[3] == .5
                    pred = archived(name, seed, kind)[mask]
                elif name in CLASSIC:
                    pred = fast_classic(name,x)
                elif kind == "Continuous":
                    pred = np.stack(rv.ola(model, x))
                elif name == "DeScoD-ECG":
                    pred = model.predict(x.astype(np.float32)[..., None])[..., 0]
                else:
                    pred = model.predict(x.astype(np.float32)[..., None], batch_size=128, verbose=0)[..., 0]
                assert pred.shape == x.shape and np.isfinite(pred).all()
                save_npz(path, prediction=pred, seconds=perf_counter()-start)
                print(kind, name, seed, a, pred.shape, round(perf_counter()-start, 1), flush=True)
        if model is not None:
            del model
            import keras
            keras.backend.clear_session()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("group", choices=["neural", "diffusion", "classic"])
    group = parser.parse_args().group
    for name in {"neural": DEEP[:-1], "diffusion": DEEP[-1:], "classic": CLASSIC}[group]:
        run(name)
