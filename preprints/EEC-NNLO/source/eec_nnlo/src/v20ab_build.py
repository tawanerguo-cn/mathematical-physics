"""Emit the finite unobserved-sphere primitive as C++ straight-line expressions."""
import os,ctypes,sys,subprocess
from fractions import Fraction
from pathlib import Path
import numpy as np
import v20ab_kernel as ker
ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT/'build'/'v20ab'
class Term:
    nodes={}
    def __init__(self,s): self.s=s
    @classmethod
    def node(cls,s):
        if s not in cls.nodes:cls.nodes[s]=cls('q'+str(len(cls.nodes)))
        return cls.nodes[s]
    def __add__(self,b):
        if b==0:return self
        return Term.node(self.s+'+'+sym(b))
    __radd__=__add__
    def __sub__(self,b):
        if b==0:return self
        if b==self:return 0
        return Term.node(self.s+'-'+sym(b))
    def __rsub__(self,b):return Term.node(sym(b)+'-'+self.s)
    def __neg__(self):return Term.node('(-'+self.s+')')
    def __mul__(self,b):
        if b==0:return 0
        if b==1:return self
        if b==-1:return -self
        return Term.node(self.s+'*'+sym(b))
    __rmul__=__mul__
    def __truediv__(self,b):
        if b==1:return self
        return Term.node(self.s+'/'+sym(b))
    def __rtruediv__(self,b):
        if b==0:return 0
        return Term.node(sym(b)+'/'+self.s)
    def __pow__(self,n):
        if n==0:return 1
        assert n>=0 and int(n)==n
        return self*self**(n-1)
def sym(x):
    if isinstance(x,Term):return x.s
    a=Fraction(x).limit_denominator(10**5)
    assert float(a)==float(x),x
    return ('R('+str(a.numerator)+')' if a.denominator==1 else
            '(R('+str(a.numerator)+')/R('+str(a.denominator)+'))')
def sqrt(x):return Term.node('root('+sym(x)+')')
def log(x):return Term.node('ln('+sym(x)+')')
def J(A,B,c,d,e,n):
    return Term.node('pair('+','.join(map(sym,(A,B,c,d,e)))+','+str(n)+')')
sqrt.J=J
def emit(name,names,func):
    Term.nodes.clear()
    args=[Term(t) for t in names]
    results=func(*args,sqrt,log)
    output=['static void '+name+'(const R *in,R *out){']
    output.extend(f'const R {a}=in[{i}];' for i,a in enumerate(names))
    output.extend('const R '+v.s+'='+s+';' for s,v in Term.nodes.items())
    output.extend('out['+str(i)+']='+sym(z)+';' for i,z in enumerate(results))
    output.append('}')
    print(name,len(Term.nodes),'operations',flush=True)
    return '\n'.join(output)
def compilation(quad=True,pp=False,opt='0'):
    BUILD.mkdir(parents=True,exist_ok=True)
    prefix='#include <cmath>\n#include <quadmath.h>\n'
    if quad:prefix+='using R=__float128;\n#define root sqrtq\n#define ln logq\n'
    else:prefix+='using R=long double;\n#define root sqrtl\n#define ln logl\n'
    prefix+=r"""
static R pair(R A,R B,R c,R d,R e,int order){
    R f=d*e/(c*c),s=1-f;
    if(s<R(1)/256){
        R v=0,u=0,h=0;
        for(int i=19;i>=0;i--){
            v=v*s+R(1)/(2*i+1);
            u=u*s+R(i+1)/(2*i+3);
            h=h*s+R((i+1)*(i+2))/(2*i+5);
        }
        R X=B/c-A/d,Y=A/c-B/e;
        if(order==2) return v/c;
        if(order==3) return (v*B/c-u*(2*f*X))/c;
        R sa=2*f*X,sb=2*f*Y,sab=2*f*(1/c-A*B/(c*c)-2*X*Y);
        return (h*sa*sb+u*(sab-B/c*sb-A/c*sa)+v*(2*A*B/(c*c)-1/c))/c;
    }
    R g=c*c-d*e,r=root(g);
    R J=ln((c+r)*(c+r)/(d*e))/(2*r);
    if(order==2) return J;
    R X=c*B-A*e,Y=c*A-B*d;
    R u=(B-c*A/d-X*J)/g;
    if(order==3) return -u;
    R v=(A-c*B/e-Y*J)/g;
    return (1-A*A/d-(c-A*B)*J-X*v-2*Y*u)/g;
}
"""
    if pp:
        import v20ab_pp as p
        prefix+=emit('plain',['x','y','z','r'],p.all_pairs)
        prefix+='\nconstexpr int nout=6,nin=4;\n'
    else:
        def both(*args):
            p,s=ker.op(*args)
            return p+s
        prefix+=emit('plain',['S','A','B','u','x'],both)
        prefix+='\nconstexpr int nout=10,nin=5;\n'
    prefix+=r"""
extern "C" __attribute__((visibility("default"))) void batch(int n,const double *a,double *o){
    for(int j=0;j<n;j++){
        R in[nin],out[nout];
        for(int i=0;i<nin;i++) in[i]=a[i];
        plain(in,out);
        for(int i=0;i<nout;i++) o[i]=double(out[i]);
        a+=nin;o+=nout;
    }
}
"""
    base=('pp' if pp else 'mix')+('q' if quad else 'l')
    path=BUILD/(base+'.cpp')
    path.write_text(prefix,encoding='ascii')
    subprocess.run(['g++','-std=c++17','-shared','-O'+opt,'-fno-fast-math',str(path),
                    '-o',str(path.with_suffix('.dll' if os.name=='nt' else '.so')),'-lquadmath'],check=True)
def bind(quad=True,pp=False):
    base=('pp' if pp else 'mix')+('q' if quad else 'l')
    lib=ctypes.CDLL(str(BUILD/(base+'.dll')),winmode=0) if os.name=='nt' else ctypes.CDLL(str(BUILD/(base+'.so')))
    f=lib.batch
    p=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.restype=None;f.argtypes=[ctypes.c_int,p,p]
    nin,nout=(4,6) if pp else (5,10)
    def batch(x):
        x=np.ascontiguousarray(x,dtype=np.float64)
        assert x.ndim==2 and x.shape[1]==nin
        o=np.empty((len(x),nout))
        f(len(x),x,o)
        if pp:
            # At the fused endpoint 1-x ~ u and y much smaller than u,
            # D3 and D4 coincide to floating-point precision. Re-evaluate
            # the same point (never drop the row) in a wider arithmetic.
            bad=np.where((~np.isfinite(o).all(axis=1))|(x[:,1]<1e-15))[0]
            if len(bad):
                from flint import arb,ctx
                from v20ab_pp import all_pairs
                with ctx.workdps(110):
                    for i in bad:
                        z=all_pairs(*map(arb,x[i]),arb.sqrt,arb.log)
                        if not all(q.is_finite() for q in z):raise ValueError('wide PP failure',x[i],z)
                        o[i]=list(map(float,z))
        if not np.isfinite(o).all():
            j=np.where(~np.isfinite(o).all(axis=1))[0][0]
            raise ValueError('nonfinite angular primitive',j,x[j],o[j])
        return o
    return batch
if __name__=='__main__':
    compilation('--long' not in sys.argv,'--pp' in sys.argv,sys.argv[-1] if sys.argv[-1].isdigit() else '0')
