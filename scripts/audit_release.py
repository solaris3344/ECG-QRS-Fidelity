#!/usr/bin/env python3
"""Check staged files and their hashes before any release."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT=Path(__file__).resolve().parents[1]
INVENTORY="manifests/release_sha256.json"
ALLOWED={".py",".md",".json",".csv",".txt",".cff",".png",".pdf"}
ROOT_OK={"LICENSE",".gitignore",".gitattributes"}
SECRET=re.compile(rb"(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{25,}|hf_[A-Za-z0-9]{28,}|-----BEGIN [A-Z ]*PRIVATE KEY-----|(?:AKIA|ASIA)[A-Z0-9]{16})")
LOCAL=re.compile(rb"(?:[A-Za-z]:[\\/]+Users[\\/]|/Users/[A-Za-z0-9_.-]+/|/home/[A-Za-z0-9_.-]+/)",re.I)
ID=re.compile(r"(?im)(?:^|,)(?:patient_id|ecg_id|filename_hr|filename_lr)(?:,|$)")


def candidates():
    for p in sorted(ROOT.rglob("*")):
        rel=p.relative_to(ROOT)
        if p.is_file() and rel.parts[0] not in {".git","build",".venv"} and not set(rel.parts)&{"__pycache__",".pytest_cache"}:
            yield rel.as_posix()


def audit(names):
    hashes={}
    for name in names:
        if name==INVENTORY:
            continue
        path=ROOT/name
        if ROOT not in path.resolve().parents or path.is_symlink():
            raise ValueError(f"External or linked path: {name}")
        if (path.suffix.lower() not in ALLOWED and name not in ROOT_OK) or "Figure_02" in name:
            raise ValueError(f"Unapproved file type or figure: {name}")
        blob=path.read_bytes()
        if path.suffix not in (".png",".pdf"):
            if SECRET.search(blob) or LOCAL.search(blob):
                raise ValueError(f"Credential pattern or workstation-specific path: {name}")
        if path.suffix==".csv" and ID.search(blob.splitlines()[0].decode("utf-8-sig")):
            raise ValueError(f"Individual ECG or patient identifier column: {name}")
        hashes[name]=hashlib.sha256(blob if path.suffix in (".png",".pdf") else blob.replace(b"\r\n",b"\n")).hexdigest()
    return hashes


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory",action="store_true",help="Write fresh hashes after reviewing the directory contents.")
    args=parser.parse_args()
    if args.inventory:
        inventory=audit(candidates())
        (ROOT/INVENTORY).write_text(json.dumps(inventory,indent=2)+"\n",encoding="utf-8")
    else:
        files=subprocess.check_output(["git","ls-files","-z"],cwd=ROOT).decode().strip("\0").split("\0")
        inventory=json.loads((ROOT/INVENTORY).read_text(encoding="utf-8"))
        if audit(files)!=inventory:
            raise ValueError("The staged/registered file set or working-file hashes differ from the reviewed inventory.")
        for path,digest in inventory.items():
            blob=subprocess.check_output(["git","show",f":{path}"],cwd=ROOT,stderr=subprocess.DEVNULL)
            if path.endswith((".png",".pdf")):
                normalized=blob
            else:
                normalized=blob.replace(b"\r\n",b"\n")
            working=(ROOT/path).read_bytes()
            expected=working if path.endswith((".png",".pdf")) else working.replace(b"\r\n",b"\n")
            if normalized!=expected:
                raise ValueError(f"Staged bytes differ from the reviewed bytes: {path}")
    print(f"Release audit passed for {len(inventory)} files (plus the checksum inventory).")


if __name__=="__main__":
    main()
