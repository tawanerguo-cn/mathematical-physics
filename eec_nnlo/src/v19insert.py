"""Integrated exponential forest, b=-epsilon. D and overlap O, not S or the full RR."""
from v9dipole import *
import sympy as sp
import v17check as check
from v17check_moment import grid
import numpy as np
from multiprocessing import Pool
def symbol():
    F,N,f=check.F,check.C,check.f
    H,A,B=check.H,check.A,check.B
    S=2*F+N;L=(2*F-N)*H+N*(A+B)
    d4=S**2/2+N*S/4
    d3=(S+N/2)*L+S*(-11*N+4*f)/24
    # finite parts of the collinear integrals after the two eikonal endpoints
    x=sp.Symbol('x')
    rates=[sp.integrate(t,(x,0,1))for t in (-2+1-x,-2+x*(1-x),1-2*x*(1-x))]
    rem=(2*F*rates[0]+N*rates[1])*(S+N/2)+f*rates[2]*(S+(2*F-N)/2)
    C=[[sp.Poly(u,F,N,f).coeff_monomial(y)for y in check.colors]+[sp.S.Zero]for u in (d4,d3,rem)]
    p=check.pair_prediction()
    assert C[0]==p[0] and all(sp.expand(u+v+w)==0 for u,v,w in zip(C[1],C[2],p[1]))
    return C
def moment(b,n,extra=()):
    u,v,g=grid(n)
    H=1/(1+u[:,None]+u[:,None]*u[None,:]);A=u[:,None]*H;B=A*u[None,:]
    w=g[:,None]*g[None,:]*u[:,None]*H**3*6*H*A*B/((H+A)*(A+B)*(B+H))
    table={}
    for i,j,k in __import__('itertools').permutations([H,A,B]):
        t=(2*i+(1+complex(b))*(j*j+k*k)+2*complex(b)*j*k)/(j*k)
        a=w*t*(i*j*k)**complex(b)
        for idx in [(2,0,0),(0,2,0),(1,1,0),(0,1,1),(1,0,0),(0,1,0),(0,0,0)]+list(extra):
            table[idx]=table.get(idx,0)+np.sum(a*(i**idx[0]*j**idx[1]*k**idx[2])**complex(b))
    return lambda idx:mp.mpc(table[idx])*cdr(-b)/mp.beta(1+b,1+b)
def val(b,m):
    g1=mp.exp(mp.euler*b)*mp.gamma(1+b)
    g2=mp.exp(2*mp.euler*b)*mp.gamma(1+2*b)
    c=cdr(-b)**2;K=c/mp.beta(1+b,1+b)**2
    L,Q,_=angular(b,True)
    H=m((2,0,0));A=m((0,2,0));J=m((1,1,0));B=m((0,1,1))
    U=[2*H,4*J-2*H,A+B+H/2-2*J,0,0]
    W=[0,2*H,2*A-H,0,0]
    Z=[0,0,0,2*H,2*A-H]
    D=[K*g1**4*u+c*g2**2*b*b*(w*L/8+z*Q/4) for u,w,z in zip(U,W,Z)]
    O=[K*g1**4*(2*u+w*(g2/g1-1))for u,w in zip(U,W)]
    return D,O
def evaluate(args):
    x,n,r,N=args;mp.dps=48
    out=[[[mp.zero for j in range(5)]for i in names]for k in range(2)]
    for j in range(n//2+1):
        t=mp.expjpi(mp.mpf(2*j)/n);b=t*mp.mpf(r)
        m=moment(b,N) if x=='C' else projection(mp.mpf(x),-b)
        for R,V in zip(out,val(b,m)):
            for p,v in zip(R,V):
                for k in range(5):p[k]+=mp.re(v/b**k)*(1 if j in (0,n//2)else 2)/n
    return out
def run():
    mp.dps=45
    C=symbol();print(C,flush=True)
    X=list(json.loads((root/'results/v9dipole.json').read_text())['points'])+['C']
    tests=[(22,'.019',56),(32,'.024',92)]
    with Pool(3)as pool:data=pool.map(evaluate,[(x,*t)for x in X for t in tests])
    fn=check.evaluator(check.combine(check.pair_prediction(),check.angular_basis()))
    cm=check.combine(check.pair_prediction(),list(map(sp.sympify,check.load('v17check')['basis_moment'])))
    results={}
    for i,x in enumerate(X):
        a,b=data[2*i:2*i+2]
        err=max(abs(u-v)/(1+abs(v))for A,B in zip(a,b)for U,V in zip(A,B)for u,v in zip(U,V))
        pred=check.at(fn,x) if x!='C' else [[mp.mpf(str(t.evalf(44)))for t in row]for row in cm]
        T=pred[0][0]/2
        rem=[int(t.p)*T/int(t.q) for t in C[2][:5]]
        v=max(abs(b[0][k][j]+(rem[k] if j else 0)-(-1)**j*pred[k][j])/(1+abs(pred[k][j]))for k in range(5)for j in [0,1])
        print(x,mp.nstr(err,5),mp.nstr(v,5),flush=True)
        results[x]=dict(D=b[0],O=b[1],S_minus_O_b3=rem,scaled=err,pole_check=v)
    (root/'results/v19insert.json').write_text(json.dumps(dict(powers=list(range(-4,1)),colors=names,hard=C,points=results),default=str,indent=1)+'\n')
if __name__=='__main__':run()
