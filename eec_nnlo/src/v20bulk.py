"""C-weight 4D RR double difference. Inputs are chart lengths squared and angles in radians."""
from pathlib import Path
import ctypes as ct
from functools import cache
import subprocess, os
import numpy as np

root=Path(__file__).resolve().parents[1]
folder=root/'build/v20bulk'
lib=folder/('bulk.dll' if os.name=='nt' else 'bulk.so')
weights=np.array([64/27,16/3,12,40/9,10])

def build():
    folder.mkdir(parents=True,exist_ok=True)
    headers=root/'build/v20ang'
    if not (headers/'exact.h').is_file():
        from v20angbuild import header
        (folder/'exact.h').write_text(header(),encoding='utf-8')
    if not (headers/'trijet.h').is_file():
        import json
        import v20angtri_build as tri
        table=json.loads((root/'results/v9factor.json').read_text(encoding='utf-8'))
        data=[]
        for i,name in enumerate(tri.names):
            tag,ch=name.split('_')
            for j,(a,b,_) in enumerate(tri.generate(tag,ch,table[tag][ch])):
                for h,p in enumerate((a,b)):
                    for m,w in p.terms():
                        assert max(m)<24
                        data.append([j,i,h,*map(int,m),str(w.numerator)+'.L/'+str(w.denominator)])
        text=['static constexpr struct {int n,i,h,r,s,v,c;R d;} num[]={']
        text.extend('{'+','.join(map(str,t))+'},' for t in sorted(data))
        (folder/'trijet.h').write_text('\n'.join(text)+'};\n',encoding='utf-8')
    src=(root/'src/v20angbulk.cpp').read_text(encoding='utf-8-sig')
    src=src.replace('static thread_local T num','static T num')
    (folder/'bulk5.h').write_text(src,encoding='utf-8')
    q=src.split('void mult(')[0].replace('#include "exact.h"','using namespace rr;')
    q=q.replace('using R=long double;', 'using R=__float128;').replace('expl(', 'expq(')
    (folder/'bulkq.h').write_text(q,encoding='utf-8')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
        '-fno-trapping-math','-shared','-static' if os.name=='nt' else '-fPIC',
        '-Ibuild/v20ang','-Ibuild/v20bulk','-Isrc','src/v20bulk.cpp','-lquadmath','-o',str(lib)],
        cwd=root,check=True)

@cache
def kernel():
    if not lib.exists():build()
    return ct.CDLL(str(lib))

def sample(j,rows,rot=2,move=True,ext=False,beta=False):
    rows=np.ascontiguousarray(np.atleast_2d(rows),dtype=float)
    assert 0<=j<3 and rows.shape[1]==9 and np.all(rows[:,:7]>0)
    assert rot in [1,2,4] and ext in [0,1,2] and (not move or np.all(rows[:,3:5]<1))
    out=np.zeros((len(rows),4 if beta else 1,5,5),dtype=float)
    kernel().bulk(len(rows),j,ct.c_void_p(rows.ctypes.data),ct.c_void_p(out.ctypes.data),
                  rot,int(move),int(ext),out.shape[1])
    assert np.all(np.isfinite(out))
    return out if beta else out[:,0]

def projected(j,rows,z=.5,rot=2,orientation=0,ext=0,which=-1):
    """Evaluate fixed-angle branches, or round-trip all branches at z=-1.

    Per unordered pair choose one detector as the solved leg. The other
    four energies are homogeneous, with three free log ratios. The list
    of rows holds five actual energy slots, not upper-bound fractions.
    Orientations 0 and 1 are standalone. Average 2 and 3 together.
    """
    rows=np.ascontiguousarray(np.atleast_2d(rows),dtype=float)
    assert 0<=j<3 and rows.shape[1]==9 and np.all(rows[:,:7]>0)
    assert rot in [1,2,4] and ext in [0,1,2] and orientation in (0,1,2,3)
    assert -1<=which<10 and (z==-1 or 0<z<1)
    out=np.zeros((len(rows),5,5))
    kernel().bulkroot(len(rows),j,ct.c_void_p(rows.ctypes.data),
        ct.c_void_p(out.ctypes.data),rot,orientation,ext,ct.c_double(z),which)
    assert np.all(np.isfinite(out))
    return out

if __name__=='__main__':build()
