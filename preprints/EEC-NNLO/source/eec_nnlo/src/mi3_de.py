"""Explicit Gauss-system reduction with transformation matrices and two checks."""
from functools import lru_cache
import sympy as sp
from mi3_eval import tab,ROOT,mp,json,specific,poles,exact

z,e=sp.symbols('z e')
A0,B0=2-2*e,5-4*e

def op(a,b):
    return sp.Matrix([[0,1],[a**2*z/(1-z),(2*a*z-a-b+1)/(1-z)]])
def fact(m):return m.applyfunc(sp.factor)
def shift(a,b,up):
    m=op(a,b)
    if up:
        u=(sp.Matrix([[a**2,2*a]])+m[1,:])/(a*(b-1))
    else:
        u=sp.Matrix([[a+b-1,1]])/(b-1)
    return fact(u.col_join(z*u.diff(z)+u*m))
@lru_cache(None)
def mat(i,j):
    if (i,j)==(-1,0):return sp.eye(2)
    assert i>=-1 and j<0 and i+j<=-1
    k=i-1 if i>=0 else i
    a,b=3-2*e+k,5-4*e+j+1
    return fact(shift(a,b,i>=0)*mat(k,j+1))
def Y(a,b,x):
    return mp.matrix([mp.beta(a,b)*mp.hyp2f1(a,a,a+b,x),
                      x*a**2/(a+b)*mp.beta(a,b)*mp.hyp2f1(a+1,a+1,a+b+1,x)])
def compute():
    mp.mp.dps=60
    idx=sorted(set(tuple(t[2:4]) for v in tab()['pairs'].values() for t,p,q in v))
    def fmt(m):return [[str(t) for t in r] for r in m.tolist()]
    out=dict(variables='z,e=epsilon',basis='Y=(I_x, z dI_x/dz) at A=2-2e, B=5-4e',
             operator='z dY/dz=M Y',M=fmt(op(A0,B0)),initial=['beta(2-2*e,5-4*e)','0'],transforms=[])
    for i,j in idx:
        t=mat(i,j)
        a,b=3-2*e+i,5-4*e+j
        assert (op(a,b)*t-z*t.diff(z)-t*op(A0,B0)).applyfunc(sp.cancel)==sp.zeros(2)
        f=sp.lambdify((z,e),t,modules='mpmath')
        errs=[]
        for x,y in [('.27','-.23'),('.91','-.71'),('.98','.013')]:
            u,v=map(mp.mpf,(x,y))
            ref=Y(3-2*v+i,5-4*v+j,u)
            val=f(u,v)*Y(2-2*v,5-4*v,u)
            errs.append(mp.norm(ref-val)/mp.norm(ref))
        assert max(errs)<mp.mpf('1e-45')
        print(i,j,'DE and shift identities OK, residual',mp.nstr(max(errs),5),flush=True)
        out['transforms'].append(dict(i=i,j=j,T=fmt(t),max_residual=mp.nstr(max(errs),7)))
    (ROOT/'results/mi3_de.json').write_text(json.dumps(out,indent=2)+'\n')
def compare():
    # Alternative extraction by symmetric extrapolation of regular analytic functions.
    mp.mp.dps=80
    z=mp.mpf('.5')
    keys=('P','S','CA','J')
    ref=poles('0.5',dps=66,taildigits=52)
    s=mp.zeta
    ref['J']=[s(2),9*s(3),38*s(4),207*s(5)-45*s(2)*s(3)]
    h=mp.mpf('0.000002')
    xx=[h*d for d in [1,-1,2,-2,3,-3,4,-4,5,-5]]
    yy=[]
    for e in xx:
        b=1-e
        G=mp.gamma(2*b)*mp.gamma(b)**2/mp.gamma(4*b)
        y=exact(e,z)
        yy.append([e**3*y[k] for k in keys[:-1]]+[G*specific(e)])
    A=mp.matrix([[e**j for j in range(len(xx))] for e in xx])
    t=A**(-1)*mp.matrix(yy)
    out={}
    for col,k in enumerate(keys):
        err=max(abs(t[i,col]-ref[k][i]) for i in range(4))
        print(k,'Laurent max abs residual',mp.nstr(err,6),flush=True)
        assert err<mp.mpf('1e-26')
        out[k]=dict(series=list(map(lambda x:mp.nstr(x,41),ref[k])),fit=[mp.nstr(t[i,col],41) for i in range(4)],max_error=mp.nstr(err,8))
    (ROOT/'results/mi3_laurent_check.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':compute();compare()
