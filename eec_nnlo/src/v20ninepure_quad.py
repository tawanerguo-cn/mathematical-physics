"""Binary128 replay for rare non-finite or very large exchange nodes."""
from v20ninepure import ROOT,WORK,lru_cache,np,subprocess
import ctypes as ct
import v20ident as ide
import v20ident_build as ib
@lru_cache(None)
def qkernel():
    source=ROOT/'src/v20ident.cpp'
    header=ib.area/'v20ident_data.hpp'
    dll=WORK/'v20ninepure_quad.dll'
    dst=WORK/'v20ninepure_quad.cpp'
    code=source.read_text(encoding='utf8')
    code=code.replace('#include <cmath>','#include <cmath>\n#include <quadmath.h>')
    code=code.replace('using R=long double;','using R=__float128;')
    for key,fn in [('sqrt','sqrtq'),('cos','cosq'),('sin','sinq'),('abs','fabsq')]:
        code=code.replace('using std::'+key+';','inline R '+key+'(R x){return '+fn+'(x);}')
    code=code.replace('std::exp(','expq(')
    code=code.replace('3.141592653589793238462643383L','3.141592653589793238462643383279502884Q')
    # Form the local subtraction in binary128 before converting back to
    # doubles. The three raw terms can be much larger than their sum.
    old='for(Row y:{t.r,t.c,t.t}){*out++=jac*y.f;*out++=jac*y.g;}'
    assert code.count(old)==1
    code=code.replace(old,'Row y=t.r-t.c-t.t; *out++=jac*y.f; *out++=jac*y.g; for(int b=0;b<4;b++) *out++=0;')
    if not dll.exists()or not dst.exists()or dst.read_text(encoding='utf8')!=code or dll.stat().st_mtime<header.stat().st_mtime:
        dst.write_text(code,encoding='utf8')
        subprocess.run(['g++','-O3','-std=gnu++17','-fno-math-errno','-shared','-mstackrealign',
                        '-static','-DWIDE','-I'+str(ib.area),str(dst),'-lquadmath','-o',str(dll)],
                       cwd=WORK,check=True)
    lib=ct.CDLL(str(dll));f=lib.ident
    f.restype=None
    f.argtypes=[ct.c_int,ct.c_void_p,ct.c_double,ct.c_int,ct.c_void_p]
    return f
def quadruple(x,z,mode,corrected=True):
    y,w=ide.chart(x)
    y=np.ascontiguousarray(y,dtype=float)
    assert (0<y).all()and(y<1).all(),y
    v=np.empty((len(y),6))
    qkernel()(len(y),y.ctypes.data,z,mode,v.ctypes.data)
    a=w*(v[:,0]-v[:,2]-v[:,4]);b=w*(v[:,1]-v[:,3])
    legacy=ide.colours(a,b).T
    if not corrected or not 0<z<1 or mode&512:return legacy
    from v20cmex_shift import colours,shift
    return legacy+w[:,None]*colours(shift(y,z,mode,p=2))
def guarded(x,z,mode,ledger,corrected=True):
    y,w=ide.chart(x)
    def compute(v,t,wide):
        # Use the C++ bare kernel directly so this archival estimator
        # cannot receive an extra endpoint shift from ib.evaluate.
        v=np.ascontiguousarray(v,dtype=float)
        h=np.empty((len(v),6))
        ib.kernel(wide).ident(len(v),ib.ptr(v),ct.c_double(z),mode,ib.ptr(h))
        return ide.colours(t*(h[:,0]-h[:,2]-h[:,4]),t*(h[:,1]-h[:,3])).T,t*np.max(abs(h),axis=1)
    a=np.min(np.minimum(y,1-y),axis=1)
    b=(4*y[:,6])%1
    r,raw=compute(y,w,False)
    use=(a<2e-5)|(b<2e-4)|(np.max(abs(r),axis=1)>8000)|~np.isfinite(r).all(1)
    if np.any(use):r[use],raw[use]=compute(y[use],w[use],True)
    risky=(~np.isfinite(r).all(1))|(np.max(abs(r),axis=1)>5.e6)|(raw>1.e13)
    if np.any(risky):
        new=quadruple(x[risky],z,mode,corrected=False)
        for i,vec in zip(np.where(risky)[0],new):
            ledger.append(dict(node=x[i].tolist(),ld=r[i].tolist()if np.isfinite(r[i]).all()else None,quad=vec.tolist()))
        r[risky]=new
    if not np.isfinite(r).all():raise FloatingPointError(('binary128',x[~np.isfinite(r).all(1)]))
    if corrected and 0<z<1 and not mode&512:
        from v20cmex_shift import colours,shift
        r+=w[:,None]*colours(shift(y,z,mode))
    return r
