"""Download the headers of Georgia, Chapman-Shaoxing and Ningbo, then only the signals labelled LVH. Files are checked by SHA-256."""
import hashlib
import re
import ssl
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

BASE = "https://physionet.org/files/challenge-2021/1.0.3/"
DEST = Path(__file__).resolve().parents[2] / "data/external/challenge2021"
SOURCES = ("georgia", "chapman_shaoxing", "ningbo")
LVH = "164873001"
local = threading.local()


class SystemCA(requests.adapters.HTTPAdapter):
    """Verify TLS against the operating system's certificate store (as curl does) instead of the bundled list."""
    def init_poolmanager(self, *a, **k):
        super().init_poolmanager(*a, ssl_context=ssl.create_default_context(), **k)

    def build_connection_pool_key_attributes(self, request, verify, cert=None):
        host, pool = super().build_connection_pool_key_attributes(request, verify, cert)
        pool.pop("ca_certs", None)
        return host, {**pool, "ssl_context": ssl.create_default_context()} if not hasattr(local, "ctx") else {**pool, "ssl_context": local.ctx}

    def cert_verify(self, conn, url, verify, cert):
        conn.cert_reqs = "CERT_REQUIRED"


def get(item):
    name, digest = item
    path = DEST / name
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == digest:
        return True
    if not hasattr(local, "s"):
        local.ctx = ssl.create_default_context()
        local.s = requests.Session()
        local.s.mount("https://", SystemCA())
    for k in range(6):
        try:
            r = local.s.get(BASE + name, timeout=60)
            if r.status_code == 200 and hashlib.sha256(r.content).hexdigest() == digest:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(r.content)
                return True
            if r.status_code in (403, 404):
                return False
        except requests.RequestException as e:
            if k == 5:
                print("gave up", name, type(e).__name__, flush=True)
        time.sleep(2 ** k)
    return False


def fetch(items, label):
    t, bad = time.time(), []
    with ThreadPoolExecutor(10) as pool:
        for n, (it, ok) in enumerate(zip(items, pool.map(get, items)), 1):
            if not ok:
                bad.append(it[0])
            if n % 2500 == 0 or n == len(items):
                print(label, n, "/", len(items), "failed", len(bad), round((time.time() - t) / 60, 1), "min", flush=True)
    return bad


def main():
    sums = {n: d for d, n in (re.split(r"\s+\*?", s.strip(), maxsplit=1) for s in (DEST / "SHA256SUMS.txt").read_text().splitlines() if s.strip())}
    heads = sorted((n, d) for n, d in sums.items() if n.endswith(".hea") and n.split("/")[1:2] and n.split("/")[1] in SOURCES)
    print({s: sum(f"/{s}/" in n for n, _ in heads) for s in SOURCES}, flush=True)
    bad = fetch(heads, "headers")
    keep = []
    for n, _ in heads:
        p = DEST / n
        if p.exists():
            dx = re.search(r"^#\s*Dx:\s*(.*)$", p.read_text(errors="replace"), re.M)
            if dx and LVH in [c.strip() for c in dx.group(1).split(",")]:
                keep.append(n[:-4] + ".mat")
    print("LVH", {s: sum(f"/{s}/" in n for n in keep) for s in SOURCES}, flush=True)
    bad += fetch([(n, sums[n]) for n in keep], "signals")
    (DEST / "lvh_records.txt").write_text("\n".join(x[:-4] for x in keep))
    print("FAILED", bad[:20], len(bad)) if bad else print("ALL DONE")
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
