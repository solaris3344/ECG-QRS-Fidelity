# Optional archive-only recalculation from existing per-record voltages. See ARCHIVE_REPLAY.md.
from pathlib import Path
import csv, sys, json
from collections import Counter
import numpy as np
archive=Path(sys.argv[1]).resolve()
inventory=Path(sys.argv[2]).resolve()
output=Path(sys.argv[3]).resolve()
src=archive
strength=src/'results'/'strengthen'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
meta={r["ecg_id"]:r["patient_id"] for r in read(inventory) if r["cohort"]=="LVH"}
arch=json.loads((strength/'ptbxl_s2_posthoc_results.json').read_text(encoding='utf-8'))["components"]
volts={(r["level"],r["method"],r["ecg_id"]):r for r in read(strength/'s2_work'/'posthoc_components.csv')}
patients=sorted(set(meta.values()))
index={p:i for i,p in enumerate(patients)}
assert len(meta)==1720 and len(patients)==1571
assert len(volts)==len(meta)*len(arch)*len(arch["0.5"])
rng=np.random.default_rng(20261211)
w=rng.multinomial(len(patients),np.full(len(patients),1/len(patients)),4000).astype(np.int16)
new={}
for level,methods in arch.items():
 new[level]={}
 for method,metrics in methods.items():
  new[level][method]={}
  for key,result in metrics.items():
   vals=[]
   for ecg,p in meta.items():
    ref=float(volts[level,"Clean reference",ecg][key])
    if ref>0:
     vals.append((float(volts[level,method,ecg][key])/ref,index[p]))
   vals.sort()
   x=np.array([v for v,_ in vals])
   groups=np.array([i for _,i in vals])
   assert len(x)==result["n"]
   value=np.median(x)
   np.testing.assert_allclose(value,result["ratio"][0],rtol=0,atol=1e-13)
   draw=[]
   for start in range(0,len(w),128):
    cumulative=w[start:start+128,groups].cumsum(axis=1,dtype=np.int32)
    n=cumulative[:,-1]
    left=(cumulative<=(n-1)[:,None]//2).sum(axis=1)
    right=(cumulative<=n[:,None]//2).sum(axis=1)
    assert (n>0).all()
    draw.extend((x[left]+x[right])/2)
   new[level][method][key]=dict(n=len(x),patients=len(set(groups)),patient=[value,*np.quantile(draw,[.025,.975]).tolist()],record=result["ratio"])
output.write_text(json.dumps(new,indent=2),encoding='utf-8')
print('verified medians and calculated patient intervals',len(arch)*len(arch['0.5'])*5)
