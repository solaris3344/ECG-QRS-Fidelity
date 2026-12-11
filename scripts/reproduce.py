#!/usr/bin/env python3
"""Reproduce publication artifacts from the distributed aggregate inputs."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ecg_qrs.tables import audit_disagreement, export


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT/"build")
    parser.add_argument("--only", choices=("tables", "figures", "all"), default="all")
    args=parser.parse_args()
    output=args.output.resolve()
    forbidden=(ROOT/"results",ROOT/"figures",ROOT/"configs",ROOT/"manifests",ROOT/"src")
    if any(output==p or p in output.parents for p in forbidden) or output==ROOT:
        parser.error("Use a build directory outside the source and frozen input directories.")
    report={"paired_lower_disagreement":audit_disagreement(ROOT/"results")}
    if args.only in ("tables","all"):
        report.update(export(ROOT/"results",output/"tables"))
    if args.only in ("figures","all"):
        from ecg_qrs import followup_figures, historical_figures
        dest=output/"figures"
        followup_figures.render(ROOT/"results"/"analysis",dest)
        historical_figures.render(ROOT/"results"/"plot_data",dest)
        historical_figures.workflow_schematic(dest)
        report["figures_regenerated"]=sorted(p.stem for p in dest.glob("Figure_*.pdf"))
        report["schematic_regenerated"]="Figure_01"
    output.mkdir(parents=True,exist_ok=True)
    (output/"reproduction.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
