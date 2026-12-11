#!/usr/bin/env python3
"""Run selected frozen analyses using a trusted, complete local research archive."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
STEPS={
    "qt-neural":("a1_infer.py","neural"),
    "qt-classical":("a1_infer.py","classic"),
    "qt-diffusion":("descod_infer.py",),
    "qt-low-noise-metrics":("a1_summary.py",),
    "qt-correction":("qt_correction.py",),
    "qt-filters":("filter_audit.py",),
    "ptb-inference":("ptb_infer.py",),
    "ptb-paired":("patient.py",),
    "ptb-waveform-intervals":("patient_waveform.py",),
    "ptb-waveform-correction":("ptb_summary.py",),
}
INPUTS=("src/robust_v2.py","src/pilot.py","results/strengthen/stage1_ptbxl.py",
        "results/strengthen2/experiment_common.py","results/strengthen2/measure_ptb.py",
        "results/strengthen2/filter_selection.json","DeepFilter_orig","ext/descod",
        "data/dataset_nv1.pkl","results/step1/outputs_test.pkl","results/robust_v2/win_meta.pkl",
        "results/robust_v2/pred","results/strengthen2/work")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step",choices=("check","legacy-example",*STEPS))
    parser.add_argument("--archive",required=True,type=Path)
    parser.add_argument("--output",type=Path,default=ROOT/"build"/"archive")
    args=parser.parse_args()
    archive=args.archive.resolve()
    out=args.output.resolve()
    if out==archive or archive in out.parents:
        parser.error("Use an output directory outside the read-only research archive.")
    if out==ROOT or (ROOT in out.parents and (out.relative_to(ROOT).parts[0]!="build")):
        parser.error("Use build/ for private outputs inside this checkout.")
    checkpoints=json.loads((ROOT/"configs"/"checkpoints.json").read_text(encoding="utf-8"))
    missing=[n for n in (*INPUTS,*(c["archive_weight_path"] for c in checkpoints)) if not (archive/n).exists()]
    if missing:
        parser.error("Missing archive files:\n  "+"\n  ".join(missing))
    env=os.environ.copy()
    env.update(BW_SOURCE=str(archive),BW_OUTPUT=str(out),PYTHONDONTWRITEBYTECODE="1",
               KERAS_BACKEND="torch",MPLBACKEND="Agg")
    folder=ROOT/"src"/"replay"
    if args.step=="check":
        for checkpoint in checkpoints:
            rel=checkpoint["archive_weight_path"]
            with (archive/rel).open("rb") as w:
                sha=hashlib.file_digest(w,"sha256").hexdigest()
            if sha!=checkpoint["sha256"]:
                parser.error(f"Checkpoint SHA-256 mismatch: {rel}")
        subprocess.run([sys.executable,"-c","import common, qt_metrics, patient, ptb_summary"],check=True,cwd=folder,env=env)
        print("Archive files, 19 checkpoint hashes and analysis imports verified. No inference or resampling was run.")
        return
    for directory in (out/"Work",out/"Tables",out/"Figures"):
        directory.mkdir(parents=True,exist_ok=True)
    if args.step=="legacy-example":
        # The external archive writes Figure 2 and other ECG examples into a private output folder.
        command=[sys.executable,"-c",
                 "from common import rv, FIG; rv.FIG_EN=str(FIG); rv.figs_en()"]
    else:
        script,*options=STEPS[args.step]
        command=[sys.executable,str(folder/script),*options]
    subprocess.run(command,check=True,cwd=folder,env=env)


if __name__=="__main__":
    main()
