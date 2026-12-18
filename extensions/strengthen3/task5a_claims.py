"""Checks of manuscript sentences against the archives (no new inference)."""
import json
from s3common import *  # noqa: F403
import pandas as pd
from measure_ptb import cohort_for
from task12_stats import positive

out = {}
meta = cohort_for("LVH").set_index("ecg_id")
d = {}
for s in range(0, len(meta), 60):
    d.update(load(WORK / f"ptb2b_LVH_{s:04d}.pkl"))
ids = sorted(d)
sex = meta.loc[ids].sex.to_numpy()
ref = np.stack([d[i][.5]["reference"] for i in ids])
raw = np.stack([d[i][.5]["methods"]["DeepFilter", "Raw"]["voltage"] for i in ids])
pos, lost = positive(ref, "Cornell", sex), None
lost = pos & ~positive(raw, "Cornell", sex)
margin = ref[:, 1] - np.where(sex == 0, 2.8, 2.0)
near = margin <= .3
out["cornell_distance"] = dict(reference_positive=int(pos.sum()), lost=int(lost.sum()), near_positive=int((pos & near).sum()), lost_near=int((lost & near).sum()),
    share_of_changes_within_0p3=float((lost & near).sum() / lost.sum()), rate_within_0p3=float((lost & near).sum() / (pos & near).sum()), rate_beyond=float((lost & ~near).sum() / (pos & ~near).sum()))
clean, noisy, rec, lev, sup, beats = cases("Native")
win = np.array(sorted({i for i, _ in beats}))
fir0 = np.load(FINAL / "Work" / f"a1_Native_{FIR_NAME}_s1_0.npz")["prediction"]
ssd = lambda e: (e ** 2).sum(-1)
A = {}
for n in ("Multibranch LANLD", FIR_NAME):
    a1 = [np.load(FINAL / "Work" / f"a1_Native_{rv.ptag(n)}_s{s}_0.npz")["prediction"] for s in (rv.SEEDS if n != FIR_NAME else [1])]
    full = [archived(n, s, "Native") for s in (rv.SEEDS if n != FIR_NAME else [1])]
    k = np.arange(len(clean)) if len(a1[0]) == len(clean) else win
    A[n] = dict(windows=len(a1[0]), ssd_clean_input=float(np.mean([ssd(p - clean[k]).mean() for p in a1])),
                ssd_original_noise_same_windows=float(np.mean([ssd(p[k] - clean[k]).mean() for p in full])), ssd_original_noise_all=float(np.mean([ssd(p - clean).mean() for p in full])))
out["native_ssd"] = A
(HERE / "task5a_claims.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
