"""Born normalized 4D RRi anchor, generated from the original crossed CDR trace."""
import cdri5 as I
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import ctypes as ct,subprocess,os,sys
import numpy as np
root=Path(__file__).resolve().parents[1]
area=root/'build/v20ident'
def header():
    group=defaultdict(lambda:[I.ZERO,I.ZERO])
    for (d,j),ab in I.data().items():
        for k in range(2):group[d][k]+=ab[k]*4**j
    edges=[(1<<i)+(1<<j)for i,j in I.EDGES]
    m={}
    rows=[];weight=[]
    for d,(a,b)in sorted(group.items()):
        f,v,g=I.coeffs(a,b)
        assert not f+2*v+4*g
        # Store the independent FFF and FAA channels only.
        h={}
        for j,w in enumerate((f,g)):
            for ex,c in w.terms():
                e=tuple(k for k,r in zip(edges,ex) for i in range(int(r)))
                assert len(e)==4
                i=m.setdefault(e,len(m))
                h.setdefault(i,[0,0])[j]=int(512*c)
                assert 512*c==int(512*c)
        if h:
            rows.append((*d,len(weight),len(h)))
            weight.extend((i,a,b) for i,(a,b) in sorted(h.items()))
    def table(name,r):
        return f'static constexpr int {name}[][{len(r[0])}]={{\n'+',\n'.join('{'+','.join(map(str,p))+'}'for p in r)+'};\n'
    print(len(m),len(rows),len(weight),flush=True)
    return table('mon',list(m))+table('den',rows)+table('wt',weight)
def dll(wide=False):
    return area/('v20ident'+str(int(wide))+('.dll'if os.name=='nt'else'.so'))
def build(wide=False,regen=False):
    area.mkdir(parents=True,exist_ok=True)
    h=area/'v20ident_data.hpp'
    if regen or not h.exists():h.write_text(header(),encoding='utf8')
    subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-shared','-mstackrealign' if wide else '-march=native',
                    '-static' if os.name=='nt'else'-fPIC','-DWIDE'if wide else'-DFAST',
                    '-Ibuild/v20ident','src/v20ident.cpp','-o',str(dll(wide))],cwd=root,check=True)
@lru_cache(None)
def kernel(wide=False):
    if not dll(wide).exists() or dll(wide).stat().st_mtime<(root/'src/v20ident.cpp').stat().st_mtime:build(wide)
    a=ct.CDLL(str(dll(wide)))
    for name in ['ident','ident_test']:
        getattr(a,name).restype=None
    return a
def ptr(a):return ct.c_void_p(a.ctypes.data)
def test(points,z=.5,wide=False,mode=0):
    x=np.ascontiguousarray(points,dtype=float)
    assert x.ndim==2 and x.shape[1]==8
    y=np.zeros((len(x),40))
    kernel(wide).ident_test(len(x),ptr(x),ct.c_double(z),mode,ptr(y))
    return y
def evaluate_legacy(points,z=.5,wide=False,mode=0):
    """Historical angle flow with untransported soft and triple radial bounds."""
    x=np.ascontiguousarray(points,dtype=float)
    assert x.ndim==2 and x.shape[1]==8
    y=np.empty((len(x),6))
    kernel(wide).ident(len(x),ptr(x),ct.c_double(z),mode,ptr(y))
    return y

def evaluate(points,z=.5,wide=False,mode=0,*,legacy=False):
    """Six columns R, A, T in (FFF,FAA) order. Combine R-A-T.

    A and T include the finite change of the lower radial bounds. The
    z<0 identity C measurement and the volume test require no correction.
    """
    y=evaluate_legacy(points,z,wide,mode)
    if not legacy and 0<z<1 and not mode&512:
        from v20cmex_shift import shift
        delta=shift(np.asarray(points,dtype=float),z,mode,int(wide))
        y[:,2:4]-=delta[:,:2]
        y[:,4]-=delta[:,2]
    return y
if __name__=='__main__':
    if '--header'in sys.argv:
        area.mkdir(parents=True,exist_ok=True)
        (area/'v20ident_data.hpp').write_text(header(),encoding='utf8')
    else:build('--wide'in sys.argv,'--regen'in sys.argv)

