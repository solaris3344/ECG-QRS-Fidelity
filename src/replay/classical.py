"""Batched implementations of the fixed, archived classical filters."""
from common import *
from scipy.signal import butter, filtfilt, firwin, fftconvolve, kaiserord

def filter_fir_extended(x,coeff):
    """Match scipy filtfilt's default odd extension and steady-state initials."""
    pad=3*len(coeff)
    x0=x.shape[-1]
    added=pad>x0
    if added:
        x=np.concatenate([x[...,::-1],x,np.repeat(x[...,-1:],pad-x0,axis=-1)],axis=-1)
    z=np.concatenate([2*x[...,:1]-x[...,1:pad+1][...,::-1],x,
                      2*x[...,-1:]-x[...,-pad-1:-1][...,::-1]],axis=-1)
    zi=np.cumsum(coeff[:0:-1])[::-1]
    for _ in range(2):
        v=fftconvolve(z,coeff[None,:],axes=-1,mode="full")[...,:z.shape[-1]]
        v[...,:len(zi)]+=z[...,:1]*zi
        z=v[...,::-1]
    z=z[...,pad:-pad]
    return z[...,x0:2*x0] if added else z


def fast_classic(name,x):
    if name==CLASSIC[2]:
        return np.stack([rv.fir067(row) for row in x])
    if name==CLASSIC[1]:
        y=x
        for cutoff,typ in ((.67,"highpass"),(150.,"lowpass")):
            b,a=butter(4,cutoff/(FS/2),typ)
            y=filtfilt(b,a,y,axis=-1)
        return y
    n,beta=kaiserord(61/4.5,.07/(FS/2))
    high=firwin(n,.67/(FS/2),window=("kaiser",beta),pass_zero="highpass")
    low=firwin(n,150/(FS/2),window=("kaiser",beta),pass_zero="lowpass")
    return np.concatenate([filter_fir_extended(filter_fir_extended(x[i:i+64],high),low)
                           for i in range(0,len(x),64)])


def equivalence():
    rng=np.random.default_rng(43)
    for width in (512,3600):
        x=rng.normal(size=(4,width))+rng.uniform(-4,4,(4,1))
        for name in CLASSIC:
            np.testing.assert_allclose(fast_classic(name,x),np.stack([rv.CL_FN[name](row) for row in x]),
                                       atol=2e-11,rtol=1e-11)
    for setting in ("Native","Continuous"):
        y=cases(setting)[1]
        picked=np.linspace(0,len(y)-1,16 if setting=="Native" else 8,dtype=int)
        for name in CLASSIC:
            np.testing.assert_allclose(fast_classic(name,y[picked]),archived(name,1,setting)[picked],
                                       atol=2e-11,rtol=1e-11)
    print("Three archived classical filters verified on real and synthetic inputs in both settings",flush=True)

if __name__=="__main__":
    equivalence()
