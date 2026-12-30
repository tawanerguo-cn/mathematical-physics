"""One-dimensional real integration after direct y-endpoint subtraction."""
from pathlib import Path
import mpmath as mp
import sympy as s
import json,time
from functools import lru_cache
BASE=Path(__file__).resolve().parents[1]/'results'
def read(file):return json.loads((BASE/file).read_text())
Z=s.Symbol('z')
def fn(expr):return s.lambdify(Z,s.sympify(expr),'mpmath')
tables=[[[fn(t) for t in vec] for vec in row] for row in read('pure5_exact.json')['expression']]
monoms=[(m,fn(h),a,b,i,j,d) for m,h,a,b,i,j,d in read('pure5_pp.json')['MeijerG']]
def closed(z):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('0<z<1 required')
    L=-mp.log1p(-z)
    vec=[1,L,L*L/2,mp.polylog(2,z)-mp.zeta(2),mp.zeta(2)]
    return [[mp.fsum(f(z)*v for f,v in zip(row,vec)) for row in mat] for mat in tables]
def direct(z):
    terms=[(m,h(z),a,b,i,j,d) for m,h,a,b,i,j,d in monoms]
    @lru_cache(None)
    def outer(x):
        Y=(1-x)/(1-z*x);r=x*(1-z)/(1-z*x)
        @lru_cache(None)
        def J(n,b):
            if b==0:return mp.mpf(1)/(n+1)
            if Y<mp.mpf('.004'):return mp.hyp2f1(b,n+1,n+2,Y)/(n+1)
            if n==0:return -mp.log(r)/Y if b==1 else 1/r
            return (J(n-1,b)-J(n-1,b-1))/Y
        out=[[mp.mpf(0)]*3 for _ in range(3)]
        for m,h,a,b,i,j,d in terms:
            fac=h*x**(a-1)*(1-x)**(1-d-i)*Y**b
            n=b-1
            if d==2:
                pole=1/r**j
                diff=-sum(J(l,j) for l in range(n))-Y*sum(J(0,l)/r**(j+1-l) for l in range(1,j+1))
                out[m][0]+=fac*pole
                out[m][2]+=fac*(diff+pole*mp.log1p(-x))
            else:out[m][1]+=fac*(J(n,j)-(J(n+1,j) if not d else 0))
        return out
    ans=[[mp.quad(lambda x:outer(x)[m][j],[0,1],maxdegree=8) if j==1 or m==2 else 0 for j in range(3)] for m in range(3)]
    return ans
if __name__=='__main__':
    mp.mp.dps=53
    output={}
    for arg in ('0.5','0.01','0.99','0.1','0.9','0.05','0.95','0.25','0.75'):
        t=time.time()
        z=mp.mpf(arg);exact=closed(z);ref=direct(z)
        err=max(abs(a-b) for row,col in zip(exact,ref) for a,b in zip(row,col))
        print(arg,mp.nstr(err,8),time.time()-t,flush=True)
        output[arg]=dict(exact=exact,direct=ref,max_abs=err)
        (BASE/'pure5_grid.json').write_text(json.dumps(output,indent=2,default=str)+'\n')
        assert err<mp.mpf('1e-35')
