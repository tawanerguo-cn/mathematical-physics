"""4D G_A hard moment of the q qbar g1 g2 cut.
T=s_12 sqrt(rho_1 rho_2), rho_i=s_ai s_bi/s_ab. Rows k=0,1, columns -2..2.
"""
from v20mixsoft import ROOT
from pathlib import Path
import json,subprocess,os,time
import numpy as np
from functools import lru_cache
BUILD=ROOT/'build/v20mixfour'
def code():
    def read(f):return (ROOT/'src'/f).read_text(encoding='utf8')
    base=read('v20four.cpp').split('inline void kernel(')[0].replace('#include "kernels.hpp"','')
    src=read('v20purefour.cpp').split('\n',2)[2]
    src=src.replace('#include "v20purefour_base.hpp"','')
    for old,new in [
     ('coll==qa?2*k-4:(coll==gg?0:2)','coll==qa?2*k-2:(coll==gg?2:1)'),
     ('const T amp=pure_gf(e[o[0]],e[o[1]],e[o[2]],e[o[3]],e[o[4]],e[o[5]])*fac;',
      '''S g{},ga{};
        const T Z[]={I.P,a.rev?I.L:I.Q,a.rev?I.Q:I.L};
        gg(e[o[0]],e[o[1]],e[o[2]],e[o[3]],e[o[4]],e[o[5]],Z[a.pos/2],g.data(),ga.data());
        const T amp=ga[0]*fac;'''),
     ('h=SUM[a.rev]-3*qa-LOG[a.rev][o[5]]','h=(SUM[a.rev]-3*qa+LOG[a.rev][o[5]])/2'),
     ('pure_gf(a,b,c,d,e,f)','a+b+c+d+e+f')]:
        assert old in src
        src=src.replace(old,new)
    return base+src
@lru_cache(None)
def build():
    BUILD.mkdir(parents=True,exist_ok=True)
    base=BUILD/'v20mixga.cpp';exe=base.with_suffix('.exe')
    raw=code()
    if not exe.exists() or not base.exists() or raw!=base.read_text(encoding='utf8') or any((ROOT/'src'/f).stat().st_mtime>exe.stat().st_mtime for f in ('v4b_geom.hpp','v4b_poly.hpp')):
        base.write_text(raw,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-Isrc',str(base),'-o',str(exe)],cwd=ROOT,check=True)
    return exe
def parts(z,n,mapping=3,az=1,tiny=1e-15):
    txt=subprocess.check_output([str(build()),*map(str,(z,n,mapping,az,tiny,0))],cwd=ROOT)
    v=np.fromstring(txt.decode(),sep=' ').reshape(2,3,5)
    assert np.isfinite(v).all()
    return v
def evaluate(z,n=16,mapping=3,az=1,tiny=1e-15):
    return parts(z,n,mapping,az,tiny).sum(1)
def prediction(z):
    from v20pure import cauchy,tree,mp
    L,H=cauchy(lambda b:[tree(mp.mpf(str(z)),b,j) for j in [0,1]])
    return np.array([[L[0],2*L[1]+k*(H[1]-L[1])-11*L[0]/6]for k in [0,1]])
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        z,n=arg.split(',');z=float(z);n=int(n)
        start=time.perf_counter()
        P=parts(z,n);r=P.sum(1);d=r[:,:2]-prediction(z)
        print(z,n,r,d,round(time.perf_counter()-start,2),flush=True)
        a=dict(z=z,n=n,parts=P.tolist(),series=r.tolist(),pole_residual=d.tolist())
        (ROOT/f'results/v20mixfour_{z}_{n}.json').write_text(json.dumps(a,allow_nan=False,indent=1)+'\n',encoding='utf8')
