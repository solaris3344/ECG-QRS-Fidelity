"""Protocol 5a: exclusions, duplicate check and power, from clean references only. No method output is computed here."""
import json
from concurrent.futures import ProcessPoolExecutor

from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
from scipy.signal import butter, resample_poly, sosfiltfilt  # noqa: E402
from scipy.stats import norm  # noqa: E402

SOS = butter(2, (.5, 40), fs=500, btype="bandpass", output="sos")
N100, MIN_OVERLAP, LIMIT = 1000, 500, .95
CHECK = (1, 7, 10)  # II, V2, V5


def prints(x500):
    """x500: (T, 3) at 500 Hz -> 3 x 1000 samples at 100 Hz."""
    return resample_poly(sosfiltfilt(SOS, x500, axis=0), 1, 5, axis=0).T.astype("float32")


def ptb_print(stem):
    import wfdb
    r = wfdb.rdrecord(str(ROOT / "data/ptb-xl" / stem), physical=True)
    n = [s.upper() for s in r.sig_name]
    x = r.p_signal[:, [n.index(k) for k in ("II", "V2", "V5")]]
    return prints(np.nan_to_num(x))


def ext_print(stem):
    import wfdb
    from task5a_run import DATA
    r = wfdb.rdrecord(str(DATA / stem), physical=True)
    n = [s.upper() for s in r.sig_name]
    return prints(np.nan_to_num(r.p_signal[:, [n.index(k) for k in ("II", "V2", "V5")]]))


def screen(stem):
    import re
    import stage1_ptbxl as old
    sys.path.insert(0, str(old.WORK / "deps"))
    import neurokit2 as nk
    from measure_ptb import KEEP, extract_peaks
    from task5a_freeze import severity
    from task5a_run import DATA, read_external
    head = (DATA / f"{stem}.hea").read_text(errors="replace")
    sex = re.search(r"^#\s*Sex:\s*(\S+)", head, re.M)
    age = re.search(r"^#\s*Age:\s*(\S+)", head, re.M)
    sex = {"male": 0, "m": 0, "female": 1, "f": 1}.get(sex.group(1).lower()) if sex else None
    row = dict(record=stem, source=stem.split("/")[1], sex=sex, age=age.group(1) if age else None, reason="", beats=0, severity=np.nan)
    x = read_external(stem)
    if isinstance(x, str):
        row["reason"] = x
    elif sex is None:
        row["reason"] = "sex unknown"
    elif (np.ptp(x[KEEP], axis=1) == 0).any():
        row["reason"] = "constant lead"
    else:
        r, peaks = extract_peaks(x, nk)
        row["beats"] = len(peaks)
        if len(peaks) < 3:
            row["reason"] = "fewer than three detected R peaks" if len(r) < 3 else "fewer than three beats inside the record"
        else:
            row["severity"] = severity(x[KEEP], peaks)
    return row


def correlate(A, B, same, batch=24):
    """All pairs (i in A, j in B) with correlation >= LIMIT in lead II, then V2 and V5 at that lag. Local normalisation over the overlap."""
    import torch
    n = 2 * N100
    lags = torch.arange(-(N100 - MIN_OVERLAP), N100 - MIN_OVERLAP + 1)
    idx = (lags % n).cuda()
    def pre(X):
        X = torch.from_numpy(X).cuda()
        X = X - X.mean(-1, keepdim=True)
        c = torch.cat([torch.zeros_like(X[..., :1]), (X * X).cumsum(-1)], -1)
        return torch.fft.rfft(X, n), c
    # corr[l] = sum_t a[t + l] b[t]; overlap in a: [max(l,0), N+min(l,0)), in b: [max(-l,0), N-max(l,0))
    l = lags.cuda()
    a0, a1 = l.clamp(min=0), N100 + l.clamp(max=0)
    b0, b1 = (-l).clamp(min=0), N100 - l.clamp(min=0)
    Fa, Ca = pre(A)
    hits = []
    for s in range(0, len(B), 1500):
        Fb, Cb = pre(B[s:s + 1500])
        eb = (Cb[..., b1] - Cb[..., b0]).clamp(min=1e-9).sqrt()
        for i in range(0, len(A), batch):
            ea = (Ca[i:i + batch][..., a1] - Ca[i:i + batch][..., a0]).clamp(min=1e-9).sqrt()
            c = torch.fft.irfft(Fa[i:i + batch, None, 0] * Fb[None, :, 0].conj(), n)[..., idx] / (ea[:, None, 0] * eb[None, :, 0])
            best, at = c.max(-1)
            for p, q in torch.nonzero(best >= LIMIT).tolist():
                g, h = i + p, s + q
                if same and h <= g:
                    continue
                k = at[p, q].item()
                o = [float((torch.fft.irfft(Fa[g, d] * Fb[q, d].conj(), n)[idx[k]] / (ea[p, d, k] * eb[q, d, k])).item()) for d in (1, 2)]
                hits.append((g, h, best[p, q].item(), *o, int(lags[k])))
    return hits


def main():
    stems = sorted((ROOT / "data/external/challenge2021/lvh_records.txt").read_text().split())
    with ProcessPoolExecutor(8) as pool:
        t = pd.DataFrame(pool.map(screen, stems, chunksize=20))
        usable = t[t.reason == ""].record.tolist()
        E = np.stack(list(pool.map(ext_print, usable, chunksize=20)))
        cache = WORK / "ptb_prints.npy"
        db = pd.read_csv(ROOT / "data/ptb-xl/ptbxl_database.csv")
        if not cache.exists():
            np.save(cache, np.stack(list(pool.map(ptb_print, db.filename_hr, chunksize=50))))
    P = np.load(cache)
    assert len(P) == len(db)
    # positive control: shifted, scaled copies of 20 PTB-XL records must be found
    test = np.stack([np.roll(P[i], 130, -1) * 1.7 for i in range(0, 20000, 1000)])
    test[..., :130] = 0
    found = {(a, b) for a, b, *c in correlate(test, P, False) if min(c[:3]) >= LIMIT}
    assert all((k, 1000 * k) in found for k in range(20)), "positive control failed"
    ex = [h for h in correlate(E, P, False)]
    inn = [h for h in correlate(E, E, True)]
    pairs = [dict(kind="PTB-XL", record=usable[a], match=f"ecg_id {db.ecg_id[b]}", r_II=c, r_V2=d, r_V5=e, lag=g) for a, b, c, d, e, g in ex] + \
            [dict(kind="external", record=usable[b], match=usable[a], r_II=c, r_V2=d, r_V5=e, lag=g) for a, b, c, d, e, g in inn]
    pairs = pd.DataFrame(pairs, columns=["kind", "record", "match", "r_II", "r_V2", "r_V5", "lag"])
    pairs["duplicate"] = pairs[["r_II", "r_V2", "r_V5"]].min(axis=1) >= LIMIT
    pairs.to_csv(TABLES / "task5a_duplicate_pairs.csv", index=False)
    dup = pairs[pairs.duplicate]
    t.loc[t.record.isin(dup[dup.kind == "PTB-XL"].record), "reason"] = "duplicate of a PTB-XL record"
    t.loc[(t.reason == "") & t.record.isin(dup[dup.kind == "external"].record), "reason"] = "duplicate within the external data"
    t["included"] = t.reason == ""
    limit = json.loads((HERE / "task5a_frozen_threshold.json").read_text())["threshold_95th"]
    t["strong_own_wander"] = t.severity > limit
    t["group"] = np.where(t.source == "georgia", "Georgia", "Chapman + Ningbo")
    t.to_csv(TABLES / "task5a_records.csv", index=False)
    inc = t[t.included]
    n = {**inc.groupby("group").size().to_dict(), "Combined": len(inc)}
    flow = dict(candidates=t.groupby("source").size().to_dict(), reasons=t[~t.included].groupby(["group", "reason"]).size().rename("n").reset_index().to_dict("records"),
                included=n, included_by_source=inc.groupby("source").size().to_dict(), strong_own_wander=inc.groupby("group").strong_own_wander.sum().to_dict(), median_severity=inc.groupby("group").severity.median().to_dict(),
                women_pct=(100 * inc.groupby("group").sex.mean()).round(1).to_dict(), lead_II_hits_checked=len(pairs), duplicates=int(pairs.duplicate.sum()))
    (HERE / "task5a_flow.json").write_text(json.dumps(flow, indent=1, default=float))
    print(json.dumps(flow, indent=1, default=float))
    # power, PTB-XL inputs, final sample sizes; first Holm step (alpha / 4)
    i = pd.read_csv(TABLES / "task5a_inputs.csv")
    rows = []
    for r in i.itertuples():
        for g, m in n.items():
            for f in (1., 2.):
                se = np.sqrt(f) * r.sd / np.sqrt(m)
                if r.outcome.startswith("Cornell") and r.a == .5:
                    rows += [dict(hypothesis="H2", model=r.model, group=g, n=m, variance_factor=f, assumption=s, power=norm.cdf((1 - d) / se - norm.ppf(1 - .025 / 4)))
                             for s, d in (("PTB-XL difference", r.mean), ("no difference", 0.))]
                elif "Median" in r.outcome:
                    z = norm.ppf(1 - .05 / 4)
                    rows.append(dict(hypothesis="H3", model=r.model, group=g, n=m, variance_factor=f, assumption="PTB-XL difference",
                                     power=max(0., norm.cdf((.01 - r.mean) / se - z) - norm.cdf((-.01 - r.mean) / se + z))))
    old = load(WORK / "ptb2b_LVH_0000.pkl")  # H1 inputs from the PTB-XL contrasts already reported
    c = pd.read_csv(TABLES / "task1_contrasts_vs_fir.csv")
    c = c[(c.cohort == "LVH") & (c.level == .5) & (c.variant == "Uncorrected") & (c.metric == "D_Cornell")]
    for r in c.itertuples():
        se0 = (r.hi - r.lo) / 3.92
        rows += [dict(hypothesis="H1 (Cornell part)", model=r.model, group=g, n=m, variance_factor=f, assumption="PTB-XL difference",
                      power=norm.cdf(r.diff / (se0 * np.sqrt(f * 1720 / m)) - norm.ppf(1 - .05 / 8))) for g, m in n.items() for f in (1., 2.)]
    p = pd.DataFrame(rows)
    p.to_csv(TABLES / "task5a_power_final.csv", index=False)
    print(p.pivot_table(index=["hypothesis", "assumption", "variance_factor", "model"], columns="group", values="power", sort=False).round(3).to_string())


if __name__ == "__main__":
    main()
