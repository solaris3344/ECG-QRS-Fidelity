"""Regenerate manuscript tables from the frozen publication and analysis inputs."""
import csv
import json
import math
from pathlib import Path
import re
import shutil

MODELS = ("DRNN", "FCN-DAE", "Vanilla L", "Vanilla NL", "LANL", "DeepFilter", "DeScoD-ECG")
CLINICAL = MODELS[2:6]
FIR = "Zero-phase FIR (0.67 Hz)"
CRITERIA = ("Sokolow-Lyon", "Cornell", "Low limb-lead voltage")
NAMES = {"LANL":"Multibranch LANL", "Sokolow-Lyon":"Sokolow–Lyon"}

def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def lookup(data, columns):
    result = {tuple(row[k] for k in columns):row for row in data}
    if len(result) != len(data):
        raise ValueError(f"Duplicate result keys for {columns}")
    return result


def vals(row, prefix=""):
    return tuple(float(row[prefix+k]) for k in ("value", "lo", "hi"))


def fmt(triple, scale=1, digits=2):
    f = lambda x:f"{0 if abs(scale*x)<0.5*10**-digits else scale*x:.{digits}f}".replace("-","−")
    v,a,b=map(f,triple)
    return f"{v} [{a}, {b}]"


def csv_grid(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))


def norm(value):
    return re.sub(r"\s+", " ", value).strip()


def table_cells(root):
    a = root/"analysis"
    t = root/"manuscript"
    clinical = lookup(rows(a/"A5_total_disagreement.csv"), ("cohort","noise","criterion","model","variant"))
    wave = lookup(rows(a/"PTB_Table_4_patient_summary.csv"), ("cohort","noise","lead","model","variant","metric"))
    interval = json.loads((a/"PTB_voltage_component_intervals.json").read_text(encoding="utf-8"))
    pt = lookup(rows(a/"A4_patient_bootstrap_results.csv"), ("cohort","noise","criterion","model","variant","comparator","metric"))
    gains = lookup(rows(a/"A1_clean_input_results.csv"), ("setting","method","noise","metric"))
    e = lookup(rows(a/"A2_error_decomposition.csv"), ("setting","method","variant","seed","metric"))
    tab = {}
    for n in (4,5,8):
        tab[f"Table_{n}.csv"] = [csv_grid(t/f"Table_{n}.csv")[0]]
    for m in (FIR,*CLINICAL):
        g = [fmt(vals(wave["LVH","Pooled",lead,m,"Uncorrected",metric],"patient_"),digits=3)
             for lead,metric in (("II","k"),("V5","k"),("II","H 25–40"))]
        rates = [fmt(vals(clinical["LVH","0.5",c,m,"Uncorrected"],"positive_to_negative_"),100,1) for c in CRITERIA[:2]]
        tab["Table_4.csv"].append([NAMES.get(m,m),*g,*rates])
        key={"LANL":"Multibranch LANL","DeepFilter":"Multibranch LANLD"}.get(m,m)
        tab["Table_5.csv"].append([NAMES.get(m,m), *[fmt(interval["0.5"][key][v]["patient"],digits=3)
                                             for v in ("SV1","RV5","RV6","RaVL","SV3")]])
    for m in MODELS:
        g=fmt(vals(gains["Native",m,"0.0","k"]),digits=3)
        ep=[fmt(vals(e["Native",m,"B1","metric-average",metric]),scale=scale,digits=d)
            for metric,scale,d in (("amplitude_energy",1,3),("orthogonal_energy",1,3),("amplitude_fraction",100,1))]
        tab["Table_8.csv"].append([NAMES.get(m,m),g,*ep])
    for j,c in enumerate(CRITERIA):
        name=f"Table_9_{'ABC'[j]}.csv"
        tab[name]=[csv_grid(t/name)[0]]
        for cohort in ("LVH","Non-LVH"):
            for a in ("0.5","1.0"):
                for m in CLINICAL:
                    k=cohort,a,c,m
                    est=[fmt(vals(clinical[*k,v],"total_disagreement_"),100,1) for v in ("Uncorrected","Scalar","Global")]
                    pair=[fmt(vals(pt[*k,"Global",cmp,"total_disagreement"]),100,2) for cmp in ("original","scalar")]
                    tab[name].append([f"{'LVH' if cohort=='LVH' else 'No LVH'} / {a}",NAMES.get(m,m),*est,*pair])
    return tab


def export(results: Path, output: Path):
    output.mkdir(parents=True, exist_ok=True)
    rebuilt = table_cells(results)
    for path in sorted((results/"manuscript").glob("*.csv")):
        if path.name in rebuilt:
            actual = rebuilt[path.name]
            reference = csv_grid(path)
            if [[norm(x) for x in row] for row in actual] != [[norm(x) for x in row] for row in reference]:
                reason = next(((a,b) for a,b in zip(actual,reference) if [norm(x) for x in a]!=[norm(x) for x in b]), None)
                raise ValueError(f"Published table mismatch for {path.name}: {reason}")
            with (output/path.name).open("w",encoding="utf-8",newline="") as f:
                csv.writer(f).writerows(actual)
        else:
            shutil.copy2(path,output/path.name)
    return {"tables_recomputed_from_aggregates":sorted(rebuilt),
            "tables_reproduced_from_frozen_snapshots":sorted(p.name for p in (results/"manuscript").glob("*.csv") if p.name not in rebuilt)}


def audit_disagreement(results):
    a = results/"analysis"
    key=("cohort","noise","criterion","model","variant")
    rates=lookup(rows(a/"A5_total_disagreement.csv"),key)
    counts=lookup(rows(a/"A5_transition_counts.csv"),key)
    if rates.keys()!=counts.keys():
        raise ValueError("Rate and count result keys differ")
    counts_lower={"original":0,"scalar":0}
    for k,r in counts.items():
        n,pn,np_=map(int,(r["n_records"],r["n_positive_to_negative"],r["n_negative_to_positive"]))
        for x,y in ((int(r["net_positive"]),np_-pn),(int(r["n_total"]),np_+pn),
                    (float(rates[k]["total_disagreement_value"]),(np_+pn)/n),
                    (float(rates[k]["net_positivity_change_value"]),(np_-pn)/n)):
            if not math.isclose(x,y,abs_tol=1e-12):
                raise ValueError(f"Transition identity violated for {k}")
        if k[-1]=="Global" and k[-2] in CLINICAL:
            for label,variant in (("original","Uncorrected"),("scalar","Scalar")):
                counts_lower[label]+= int(r["n_total"]) < int(counts[*k[:-1],variant]["n_total"])
    if counts_lower!={"original":37,"scalar":35}:
        raise ValueError(f"Unexpected paired reduction counts: {counts_lower}")
    return counts_lower
