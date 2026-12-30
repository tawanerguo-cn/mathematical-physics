"""Analytic single-soft factor K times the four-leg hard G_F.
Each output row fixes which of the two gluons precedes the soft emission.
"""
from v20mixsoft import ROOT,mp,powers
import numpy as np
from functools import lru_cache
import time,subprocess,json
BUILD=ROOT/'build/v20mixinsert'
def read(f):return (ROOT/'src'/f).read_text(encoding='utf8')
def source():
    base=read('v20four.cpp').split('inline void kernel(')[0].replace('mxrate=12','mxrate=32')
    base=base.replace('#include "kernels.hpp"','').replace('#include "v4b_poly.hpp"','')
    gf=read('v4b_poly.hpp').split('inline void gg(')[1].split('{',1)[1].split('const T x302=')[0]
    base+='\ninline T pure_gf(T a,T b,T c,T d,T e,T f){'+gf
    base+='\nconst T Y=1/((U+f)*(V+f)); return x301*(Y*Y/(4*b*c*d*e));}\n'
    with mp.workdps(40):
        table='\n'.join('static constexpr Poly '+k+'={'+','.join(mp.nstr(v,20)+'L'for v in q)+'};'for k,q in zip('ABC',powers(60)))
    insert=read('v20mixinsert.hpp').replace('// TABLE',table)
    src=read('v20purefour.cpp').split('#include "v20purefour_base.hpp"')[1]
    src=src.replace('void block(',insert+'\nvoid block(')
    src=src.replace('int row,rev,pos,shift;','int row,rev,pos,shift; bool xp,yp; T fac; Cache cache[2];')
    u=src.index('            for(int k=0;k<2;k++){')
    v=src.index('        }\n        for(int bi=',u)
    src=src[:u]+'''            a.xp=h[0].px;a.yp=h[0].py;a.fac=fac;
            const int coll=sector>=4?5:(a.rev?3:1);
            for(int k=0;k<2;k++){
                a.cache[k].num=int(xi==n)+int(yi==n);
                sample<true>(nullptr,ord[pos],coll,k,a.xp,a.yp,chart,ext,u,v,K,0,out[k][a.row],a.cache[k]);
            }
'''+src[v:]
    u=src.index('                const T qa=LOG')
    v=src.index('int main(')
    src=src[:u]+'''                const int coll=sector>=4?5:(a.rev?3:1);
                for(int k=0;k<2;k++)sample<false>(LOG[a.rev],o,coll,k,a.xp,a.yp,chart,ext,u,v,K,a.fac*amp,out[k][a.row],a.cache[k]);
            }
        }
    }
}
'''+src[v:]
    return base+src
@lru_cache(None)
def build(ordered=False):
    BUILD.mkdir(parents=True,exist_ok=True)
    cpp=BUILD/('ordered.cpp' if ordered else 'insert.cpp');exe=cpp.with_suffix('.exe')
    raw=('#define V20MIX_ORDERED\n'if ordered else '')+source()
    if not exe.exists() or not cpp.exists() or raw!=cpp.read_text(encoding='utf8') or any((ROOT/'src'/f).stat().st_mtime>exe.stat().st_mtime for f in ('v4b_geom.hpp','exch.cpp')):
        cpp.write_text(raw,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-Isrc',str(cpp),'-o',str(exe)],cwd=ROOT,check=True)
    return exe
def parts(z,n,mapping=3,az=1,tiny=1e-15,ordered=False):
    txt=subprocess.check_output([str(build(ordered)),*map(str,(z,n,mapping,az,tiny,0))],cwd=ROOT)
    v=np.fromstring(txt.decode(),sep=' ').reshape(2,3,5)
    assert np.isfinite(v).all()
    return v
def evaluate(z,n=16,mapping=3,az=1,tiny=1e-15,ordered=False):
    return parts(z,n,mapping,az,tiny,ordered).sum((0,1))
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        ordered=arg.startswith('o')
        z,n=arg.lstrip('o').split(',');z=float(z);n=int(n)
        start=time.perf_counter();P=parts(z,n,ordered=ordered);r=P.sum((0,1))
        print(z,n,r,P.sum(1),round(time.perf_counter()-start,2),flush=True)
        a=dict(z=z,n=n,parts=P.tolist(),series=r.tolist(),ordered=ordered)
        tag='ordered'if ordered else'full'
        (ROOT/f'results/v20mixinsert_{tag}_{z}_{n}.json').write_text(json.dumps(a,allow_nan=False,indent=1)+'\n',encoding='utf8')
