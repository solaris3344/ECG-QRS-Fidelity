"""Frozen DeScoD clean-input predictions with explicit paired inference draws."""
from common import *
from a1_infer import inputs
import argparse
from time import perf_counter

import torch

def load_frozen():
    model, _ = rv._descod_model()
    path = ROOT/"models/stageC/DeScoD_s1/model.pth"
    model.load_state_dict(torch.load(path,map_location="cuda",weights_only=True),strict=True)
    return model.eval()


def predict(model,x,amp,batch=320,first=0):
    values=[]
    with torch.inference_mode():
        for start in range(0,len(x),batch):
            torch.manual_seed(20261211+first+start)
            a=torch.as_tensor(np.asarray(x[start:start+batch],dtype=np.float32),device="cuda")[:,None,:]
            with torch.autocast("cuda",enabled=amp,dtype=torch.float16):
                out=sum(model.denoising(a).float() for _ in range(10))/10
            values.append(out[:,0,:].cpu().numpy())
    return np.concatenate(values)


def continuous(model,x,amp):
    length,hop=512,256
    pad=np.pad(x,((0,0),(length,length)),mode="reflect")
    starts=np.arange(0,pad.shape[1]-length+1,hop)
    frames=np.lib.stride_tricks.sliding_window_view(pad,length,axis=-1)[:,starts].reshape(-1,length)
    pred=predict(model,frames,amp).reshape(len(x),len(starts),length)
    w=np.hanning(length+1)[:length]
    add=np.zeros_like(pad)
    norm=np.zeros(pad.shape[1])
    for start, y in zip(starts,pred.transpose(1,0,2)):
        add[:,start:start+length]+=w*y
        norm[start:start+length]+=w
    return (add/np.maximum(norm,1e-12))[:,length:length+x.shape[1]]


def precision_check(model,x):
    subset=x[np.linspace(0,len(x)-1,32,dtype=int)]
    elapsed=[]
    runs=[]
    for amp in (False,True):
        start=perf_counter()
        p=predict(model,subset,amp)
        elapsed.append(perf_counter()-start)
        runs.append(p)
    rms=np.sqrt(np.mean((runs[0]-runs[1])**2))
    reference=np.sqrt(np.mean(runs[0]**2))
    relative=rms/reference
    if not np.isfinite(relative) or relative>.01:
        raise ValueError(f"Precision audit failed: {relative:.6g}")
    stats={"sample_windows":len(subset),"fp32_seconds":elapsed[0],"amp_seconds":elapsed[1],
           "relative_signal_rms_difference":float(relative),"absolute_rms_difference_mv":float(rms),"test_inputs_used_for_precision_check":False}
    (WORK/"descod_precision.json").write_text(json.dumps(stats,indent=2),encoding="utf8")
    print(stats,flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--full",action="store_true")
    opts=parser.parse_args()
    model=load_frozen()
    validation=load(ROOT/"data/dataset_nv1.pkl")[0][::155]
    precision_check(model,validation.squeeze(-1))
    z,noise=inputs("Native")
    annotated=np.array([i for i,_ in cases("Native")[5]])
    if not opts.full:
        for a in LEVELS:
            x=z[annotated]+a*noise[annotated]
            f=WORK/f"a1_Native_DeScoD-ECG_s1_{a:g}_annotated.npz"
            if not f.exists():
                start=perf_counter()
                p=predict(model,x,True)
                save_npz(f,prediction=p,indices=annotated,seconds=perf_counter()-start)
                print("Native annotated",a,len(p),round(perf_counter()-start,1),flush=True)
        z,noise=inputs("Continuous")
        for a in LEVELS:
            f=WORK/f"a1_Continuous_DeScoD-ECG_s1_{a:g}.npz"
            if not f.exists():
                start=perf_counter()
                mask=cases("Continuous")[3]==.5
                p=archived("DeScoD-ECG",1,"Continuous")[mask] if a==.5 else continuous(model,z+a*noise,True)
                save_npz(f,prediction=p,seconds=perf_counter()-start)
                print("Continuous",a,len(p),round(perf_counter()-start,1),flush=True)
    else:
        for a in LEVELS:
            dest=WORK/f"a1_Native_DeScoD-ECG_s1_{a:g}.npz"
            if dest.exists():
                continue
            block=1280
            cells=[]
            for start in range(0,len(z),block):
                f=WORK/f"descod_full_{a:g}_{start:05d}.npz"
                if not f.exists():
                    clock=perf_counter()
                    p=predict(model,z[start:start+block]+a*noise[start:start+block],True,first=start)
                    save_npz(f,prediction=p,seconds=perf_counter()-clock)
                    print("Native full",a,start,len(p),round(perf_counter()-clock,1),flush=True)
                with np.load(f) as file:
                    cells.append(file["prediction"])
            save_npz(dest,prediction=np.concatenate(cells))

if __name__ == "__main__":
    main()
