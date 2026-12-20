"""Addendum 5a: sample-size inputs from PTB-XL (LVH cohort) and normal-approximation power. Nothing external is read."""
from s3common import *  # noqa: F403
import pandas as pd
from scipy.stats import norm
from measure_ptb import cohort_for
from task12_stats import positive

FC = {"Vanilla L": "LP1", "Vanilla NL": "LP1", "LANL": "LP1", "DeepFilter": "LP2"}
MARGIN, Z = 1.0, norm.ppf(.975)
RPP = 20678 / 15742   # Georgia recordings per patient (Perez Alday et al. 2021, Table 1)
N = {"Georgia, 1232 ECGs": 1232, "Georgia, 1232 / 1.31": 1232 / RPP, "Chapman + Ningbo, 647": 647, "Georgia / 1.31 + Chapman + Ningbo": 1232 / RPP + 647, "SPH, 209": 209}
meta = cohort_for("LVH").set_index("ecg_id")
d = {}
for s in range(0, len(meta), 60):
    d.update(load(WORK / f"ptb2b_LVH_{s:04d}.pkl"))
ids = sorted(d)
sex = meta.loc[ids].sex.to_numpy()
inputs, power = [], []
for m, fc in FC.items():
    for a in (.5, 1.):
        ref = positive(np.stack([d[i][a]["reference"] for i in ids]), "Cornell", sex)
        e = {k: positive(np.stack([d[i][a]["methods"][k]["voltage"] for i in ids]), "Cornell", sex) != ref
             for k in ((m, fc), ("FIR 0.67 Hz", "plain"))}
        diff = 100. * (e[m, fc].astype(float) - e["FIR 0.67 Hz", "plain"])
        row = dict(model=m, a=a, outcome="Cornell D, x_lp - FIR (pp)", mean=diff.mean(), sd=diff.std(ddof=1), discordant_pct=100 * np.mean(diff != 0))
        inputs.append(row)
        for true, tl in ((diff.mean(), "PTB-XL estimate"), (0., "no true difference")):
            for infl in (1., 2.):
                for nm, n in N.items():
                    sd = np.sqrt(infl) * row["sd"]
                    power.append(dict(model=m, a=a, test="Cornell non-inferiority, 1 pp", assumption=tl, variance_factor=infl, sample=nm,
                                      power=norm.cdf((MARGIN - true) / (sd / np.sqrt(n)) - Z)))
    for comp, cn in ((("FIR 0.67 Hz", "plain"), "FIR 0.67 Hz"), (("Median", "LP1"), "Median + LP 1 Hz")):
        x = np.array([d[i][1.]["methods"][m, fc]["st"].mean() - d[i][1.]["methods"][comp]["st"].mean() for i in ids])
        x = x[np.isfinite(x)]
        inputs.append(dict(model=m, a=1., outcome=f"ST error, x_lp - {cn} (mV)", mean=x.mean(), sd=x.std(ddof=1)))
        for infl in (1., 2.):
            for nm, n in N.items():
                # Bonferroni over four models, a lower bound for Holm
                power.append(dict(model=m, a=1., test=f"ST lower than {cn}", assumption="PTB-XL estimate", variance_factor=infl, sample=nm,
                                  power=norm.cdf(-x.mean() / (np.sqrt(infl) * x.std(ddof=1) / np.sqrt(n)) - norm.ppf(1 - .05 / 8))))
inputs, power = pd.DataFrame(inputs), pd.DataFrame(power)
inputs.to_csv(TABLES / "task5a_inputs.csv", index=False)
power.to_csv(TABLES / "task5a_power.csv", index=False)
print(inputs.round(4).to_string())
print(power.pivot_table(index=["test", "a", "model", "assumption", "variance_factor"], columns="sample", values="power", sort=False).round(3).to_string())
