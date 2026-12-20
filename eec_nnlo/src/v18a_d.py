"""Pair a nested ten-edge minimum cut for D5 with identical thresholds for A,B."""
import numpy as np,json,ctypes as ct,subprocess as sp
from pathlib import Path
from scipy.stats import qmc
from multiprocessing import Pool
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v18a'
CUT=np.array([10.**-i for i in range(9,2,-1)])
def build():
    WORK.mkdir(exist_ok=True)
    src=(ROOT/'src/v5d5.cpp').read_text()
    # only I_0, direct multiplication replaces spline
    src=src[:src.index('  double t=T*log(r/s)')]+'''  acc.d[27]+=weight*.25*p[i].e*p[j].e*r*s;
'''+src[src.index(' }\n}',src.index('  double t=T*log(r/s)')):]
    (WORK/'d.cpp').write_text(src)
    sp.run(['g++','-O3','-march=native','-std=c++17','-shared','-fPIC','-fno-math-errno','d.cpp',str(ROOT/'build/v5d5/kernel.o'),'-l:libgfortran.so.5','-o','d.so'],cwd=WORK,check=True)
def sample(x,mode=5):
    lib=ct.CDLL(str(WORK/'d.so'))
    p=lambda a:ct.c_void_p(a.ctypes.data)
    r=np.zeros((len(x),32*len(CUT)+1))
    assert not lib.scan(len(x),p(x),p(r),mode,len(CUT),p(CUT))
    y=r[:,27:-1:32]
    assert np.isfinite(y).all()
    return y
def trial(seed):
    g=qmc.Sobol(9,bits=52,seed=seed)
    m=2**power
    v=0;peak=0
    for i in range(0,m,4096):
        y=sample(g.random(4096))
        v+=y.sum(0)/m
        peak=np.maximum(peak,abs(y).max(0)/m)
    print(seed,v.round(4),peak.round(4),flush=True)
    return v,peak
if __name__=='__main__':
    build()
    power=17;seeds=list(range(18501,18513))
    with Pool(2)as p:arr=p.map(trial,seeds)
    v,peak=map(np.array,zip(*arr));res=dict(cuts=CUT.tolist(),power=power,seeds=seeds,scope='I0 D5 narrow gate, common raw cut',values=v.tolist(),peak=peak.tolist())
    (ROOT/'results/v18a_d.json').write_text(json.dumps(res)+'\n')
    print(v.mean(0),v.std(0,ddof=1)/np.sqrt(len(v)))
