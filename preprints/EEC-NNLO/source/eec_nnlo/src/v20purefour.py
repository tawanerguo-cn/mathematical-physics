"""4D Born-normalized G_F with (rho1*rho2*s_ab**k)**nu, k=0,1."""
from pathlib import Path
import subprocess,sys,json,time
import numpy as np
from functools import lru_cache

root=Path(__file__).resolve().parents[1]
folder=root/'build'/'v20purefour'
exe=folder/'v20purefour.exe'
inputs=['v20purefour.cpp','v20four.cpp','v4b_geom.hpp','v4b_poly.hpp','exch.cpp']


def build():
    folder.mkdir(parents=True,exist_ok=True)
    def read(name):
        return (root/'src'/name).read_text(encoding='utf8')
    base=read('v20four.cpp').split('inline void kernel(')[0]
    base=base.replace('#include "kernels.hpp"','').replace('#include "v4b_poly.hpp"','')
    gf=read('v4b_poly.hpp').split('inline void gg(')[1].split('{',1)[1].split('const T x302=')[0]
    assert 'const T x301=' in gf and 'F[0]+=x301*I;' in read('v4b_poly.hpp')
    base+='\ninline T pure_gf(T a,T b,T c,T d,T e,T f){'+gf
    base+='\nconst T Y=1/((U+f)*(V+f)); return x301*(Y*Y/(4*b*c*d*e));}\n'
    (folder/'v20purefour_base.hpp').write_text(base,encoding='utf8')
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-Isrc','-Ibuild/v20purefour',
                    'src/v20purefour.cpp','-o','build/v20purefour/v20purefour.exe'],cwd=root,check=True)


def parts(z,n=16,mapping=2,az=1,tiny=1e-15,ratio=False):
    if not exe.exists() or any((root/'src'/s).stat().st_mtime>exe.stat().st_mtime for s in inputs):
        build()
    txt=subprocess.check_output([str(exe),*map(str,(z,n,mapping,az,tiny,int(ratio)))],cwd=root)
    out=np.fromstring(txt.decode(),sep=' ').reshape(2,3,5)
    if not np.all(np.isfinite(out)):raise ArithmeticError((z,n,mapping,az))
    return out


def evaluate(z,n=16,mapping=2,az=1,tiny=1e-15,ratio=False):
    """Rows k=0,1. Columns nu^-2, nu^-1, nu^0, nu^1, nu^2."""
    return parts(z,n,mapping,az,tiny,ratio).sum(axis=1)


@lru_cache(None)
def pole_formula():
    import sympy as s
    T,_,H,A=map(s.sympify,json.loads((root/'results'/'v17check.json').read_text(encoding='utf8'))['basis'])
    return [(s.expand(2*T),s.expand(2*(A+k*H)-3*T)) for k in range(2)]


def poles(z,dps=35):
    import sympy as s
    x=s.Rational(str(z))
    t={'z':x,'M':s.log(1-x),'L':s.log(x),'D':s.polylog(2,x)}
    return [[v.subs(t).evalf(dps) for v in row]for row in pole_formula()]


if __name__=='__main__':
    if '--build'in sys.argv:build()
    for arg in sys.argv[1:]:
        if arg.startswith('--'):continue
        t=time.monotonic();n=int(arg)
        out=parts(.5,n)
        print(n,out.tolist(),out.sum(axis=1).tolist(),round(time.monotonic()-t,3),flush=True)
