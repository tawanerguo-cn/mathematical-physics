"""Finite-cut importance sampling with quartic antenna histories and complete control reassembly."""
from v18a import ROOT,ct,Pool,json,CUT,qmc,np,sp
from pathlib import Path
from time import monotonic
import os
WORK=ROOT/'build/v19a'
def build():
    import v18a
    prev=v18a.WORK
    WORK.mkdir(exist_ok=True,parents=True)
    v18a.WORK=WORK
    # regenerate the exact same repaired callback in a private directory, changing proposal
    orig=sp.run
    def modified(args,**kw):
        if args[0]=='g++':
            p=WORK/'abfix.cpp'
            src=p.read_text()
            src=src.replace('static constexpr double low=1.e-6','static constexpr double low=1.e-9')
            ix=src.index('extern "C" void run18')
            src=src[:ix]+(ROOT/'src/v19a.cpp').read_text()
            p.write_text(src)
        orig(args,**kw)
    sp.run=modified
    try:v18a.build(True)
    finally:sp.run=orig;v18a.WORK=prev
def sample(x):
    y=np.zeros((len(x),8))
    lib=ct.CDLL(str(WORK/'abfix.so'))
    lib.run19(len(x),ct.c_double(CUT[0]),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data))
    assert np.isfinite(y).all()
    return y
def trial(seed,power):
    now=monotonic()
    g=qmc.Sobol(9,bits=52,seed=seed)
    v=0;peak=0
    N=2**power
    for i in range(0,N,4096):
        x=sample(g.random(4096))
        a,b,w,u,p,q=x[:,2:].T
        h=72*(a-w+p)+8*(b-u+q);z=72*(w-p)+8*(u-q)
        y=np.column_stack([h,z,h+z])
        v+=np.array([y[x[:,0]>c].sum(0)for c in CUT])/N
        peak=np.maximum(peak,np.array([abs(y[x[:,0]>c]).max(0)for c in CUT])/N)
    print(seed,monotonic()-now,v[:,0].round(1),v[:,1].round(1),peak[0].round(1),flush=True)
    return v,peak
def run(power=16,count=12):
    build()
    seeds=list(range(19100,19100+count))
    with Pool(2)as p:
        data=[]
        for a in p.imap(one,[(seed,power) for seed in seeds]):
            data.append(a)
            v,peak=map(np.array,zip(*data))
            obj=dict(power=power,seeds=seeds[:len(data)],cuts=CUT.tolist(),columns=['H','Z','AB'],values=v.tolist(),peak=peak.tolist())
            (ROOT/'results/v19a.json').write_text(json.dumps(obj)+'\n')
def one(a):return trial(*a)
if __name__=='__main__':run()
