"""Elementary leading poles of the integrated PG/PP/PS subgraphs."""
from functools import lru_cache
from math import comb
import sympy as s
from mi3_eval import tab,ROOT,json,mp,poles
from mi3_reduce import getpole
z,L=s.symbols('z L')
@lru_cache(None)
def xint(A,B):
    v=0
    for i in range(A):
        for j in range(B):
            a=i+j-A+1
            val=(1-(1-z)**a)/a if a else -L
            v+=(-1)**i*comb(A-1,i)*comb(B-1,j)*(z-1)**(B-1-j)*val
    return s.factor(v/z**(A+B-1))
def residue(table):
    n=getpole(table)
    def term(key,p,q):
        r,c,i,j,m=key
        k=next(l for l,t in enumerate(q) if t)
        if k<n:return 0
        assert not m and k==n
        return s.Rational(p[0],768*q[k])*z**r*(1-z)**c*xint(3+i,5+j)
    return n,s.factor(sum(term(*u) for u in table))
if __name__=='__main__':
    mp.mp.dps=60
    out={}
    for source,prefix in [(tab(),'PG_'),(json.loads((ROOT/'results/mi3_extra.json').read_text()),'')]:
        pts=['.17','.50','.91']
        ref=[poles(t,dps=65,taildigits=45,table=source) for t in pts]
        for k,v in source['groups'].items():
            n,r=residue(v)
            f=s.lambdify((z,L),r,modules='mpmath')
            err=max(abs(f(mp.mpf(t),mp.log1p(-mp.mpf(t)))-d[k][3-n]) for t,d in zip(pts,ref))
            print(prefix+k,n,r,mp.nstr(err,5))
            assert err<mp.mpf('1e-38')
            out[prefix+k]=dict(power=-n,expression=str(r),max_abs_error=mp.nstr(err,8))
    (ROOT/'results/mi3_residues.json').write_text(json.dumps(dict(L='log(1-z)',groups=out),indent=1)+'\n')
