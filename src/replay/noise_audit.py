"""Verify realized NSTDB slices against every archived QT input residual."""
from common import *


def native(clean,noisy,noise,known=None):
    width=clean.shape[1]
    count=len(noise)//width
    segments=noise[:count*width].reshape(count,width)
    out=[]
    largest=0.
    for start in range(0,len(clean),2048):
        a=clean[start:start+2048]
        n=noisy[start:start+2048]-a
        seg=segments[(np.arange(len(n))+start)%count]
        beta=np.sum(n*seg,axis=-1)/np.sum(seg**2,axis=-1)
        exact=beta[:,None]*seg
        np.testing.assert_allclose(n,exact,rtol=1e-6,atol=2e-7)
        amplitude=beta*np.ptp(seg,axis=1)/np.ptp(a,axis=1)
        np.testing.assert_allclose(amplitude,np.round(amplitude,2),atol=5e-7,rtol=0)
        assert ((amplitude>=.20-1e-6)&(amplitude<=1.99+1e-6)).all()
        if known is not None:
            np.testing.assert_allclose(amplitude,known[start:start+len(n)],atol=5e-7,rtol=0)
        largest=max(largest,float(abs(n-exact).max()))
        out.extend(amplitude)
    return dict(windows=len(out),min_a=min(out),max_a=max(out),largest_residual_difference=largest,
                count_distinct_nstdb_windows=count)


def main():
    bw,_=load(ROOT/"data/NoiseBWL.pkl")
    bw=np.asarray(bw)
    assert bw.ndim==2 and bw.shape[1]==2
    midpoint=len(bw)//2
    n_train=bw[:midpoint,0]
    n_test=bw[midpoint:-1,1]
    verified=pilot.noise_halves()
    np.testing.assert_array_equal(verified["train"],n_train)
    np.testing.assert_array_equal(verified["test"],n_test)
    x,y,tx,ty=load(ROOT/"data/dataset_nv1.pkl")
    train=native(y[...,0],x[...,0],n_train)
    test=native(ty[...,0],tx[...,0],n_test,np.load(ROOT/"data/rnd_test_nv1.npy"))
    data=load(ROOT/"results/step1/outputs_test.pkl")
    for row in data:
        start=row["noise_offset"]
        clean=row["x"]
        seg=n_test[start:start+len(clean)]
        n=row["level"]*np.ptp(clean)/np.ptp(seg)*seg
        np.testing.assert_allclose(row["y"]-clean,n,atol=2e-7,rtol=1e-6)
    f=OUT/"EXPERIMENT_MANIFEST.json"
    old=json.loads(f.read_text(encoding="utf-8"))
    old["noise"]["reconstruction"]=dict(native_train_and_validation=train,native_test=test,
        continuous_test_windows=len(data),train_channel=0,train_interval=[0,midpoint],
        test_channel=1,test_interval=[midpoint,len(bw)-1],train_test_intersection_empty=True)
    f.write_text(json.dumps(old,indent=2,ensure_ascii=False),encoding="utf8")
    print(train,test,"and",len(data),"continuous cases verified",flush=True)

if __name__=="__main__":
    main()
