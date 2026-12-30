"""Five rational rays for the 1/b + R part of the Pfaff-transformed edge master."""
from v20jetr import ring
from v20jet4 import results
import json

def density(Q):
    x,g,l,t,v=Q
    X,Z,L,T,V=(1+z for z in Q)
    N=X*Z*L-g*l
    j=T+v
    d=1+x*Z
    D=T*V+x*v
    W=g*N*T*v*j/(x*t*Z**4*L**3*V*d**3*D**4)
    R=x*g*t*T*L/(X*j*(t*L+l))
    P=x*N**4*t**2*v**6*T**5*V/(X*Z**2*L**3*g*d**2*(t*L+l)*j**3*D**8)
    return W,R,P
def back(Q):
    x,g,l,t,v=Q
    Z,L,T,V=1+g,1+l,1+t,1+v
    d=1+x*Z
    N=g+d*L
    return d*Z*L*T/(N*v),d*(g*l+t*Z*L)/N,x*Z,d*L/g,l*T*V/(t*v)

def jacobian(Q):
    x,g,l,t,v=Q
    Z,L,T,V=1+g,1+l,1+t,1+v
    d=1+x*Z
    N=g+d*L
    return d**3*Z**2*L**2*T**2*V*(g*l+t*Z*L)/(g**2*N**2*v**3*t**2)

def inverse(Q):
    y,r,s,a,u=Q
    C=1+a/(1+s)
    rho,lam=(1+a)*r/(1+s),(1+a)*y/(1+s)
    v=(C+rho)/lam
    l=rho*u/(u+C+rho+lam)
    t=(rho-l)/(C+l)
    g=(1+s)*(1+l)/a
    return s/(1+g),g,l,t,v
def orig(Q):
    y,r,s,a,t=Q
    A=1+a
    P=A*(1+y+r)+s
    X=A+s
    K=A*(1+r)+s
    S=1+y+r+s
    D=A*(1+y)+s+t*(1+s)
    H=P*X+t*(1+s)*K
    F0=P+t*(1+r+s)
    F1=P+t*K
    M=P+t*(1+s+r*A)
    return y*D/(s*S**4*H**2), y*s*M**2/(D*F0*F1), y**4*r*s*H**3/(S**8*D**3*F0*F1)
def check():
    import mpmath as mp
    from fractions import Fraction as F
    tests=[]
    with mp.workdps(60):
        for Q in ((1,2,3,4,5),(3,1,3,1,2),('0.17','4.82','0.02','0.37','0.95')):
            R=tuple(map(F,Q))
            assert inverse(back(R))==R
            w,r,p=density(R)
            u,v,z=orig(back(R))
            assert (w,r,p)==(jacobian(R)*u,v,z)
            Q=tuple(map(mp.mpf,Q))
            J=abs(mp.det(mp.matrix([[mp.diff(lambda z:back(Q[:j]+(z,)+Q[j+1:])[i],Q[j])
                              for j in range(5)]for i in range(5)])))
            err=abs(J/jacobian(Q)-1)
            assert err<mp.mpf('1e-55')
            tests.append(dict(point=list(map(str,R)),exact=True,jacobian_error=mp.nstr(err,5)))
    return tests

def start():
    from v20rayform import Mat,Set,add,eye
    x,g,l,t,v=ring().gens()[:5]
    X,Z,L,T,V=(1+z for z in (x,g,l,t,v))
    N=X*Z*L-g*l
    j=T+v
    d=1+x*Z
    D=T*V+x*v
    h=t*L+l
    W=[(g,1),(N,1),(T,1),(v,1),(j,1),(x,-1),(t,-1),(Z,-4),(L,-3),(V,-1),(d,-3),(D,-4)]
    R=[(x,1),(g,1),(t,1),(T,1),(L,1),(X,-1),(j,-1),(h,-1)]
    P=[(x,1),(N,4),(t,2),(v,6),(T,5),(V,1),(X,-1),(Z,-2),(L,-3),(g,-1),(d,-2),(h,-1),(j,-3),(D,-8)]
    H={}
    for f,q in P:add(H,f,eye(1),q)
    add(H,l,Mat(1,1))
    K=Set(H)
    out={}
    for k,V0 in enumerate((W,W+R)):
        p,u=K.product(V0)
        M=Mat(8,1);M[k,0]=p;out[u]=M
    return H,out
def integral(order=(2,1,0,3,4),verbose=True,details=None,part=None):
    from v20stage import Stage,eye
    from v20rayform import Set,deg,zero
    from v20jthirteen_fast import fast
    from v20last import mzv
    from v20jetdbl_general_prepare import terminal
    from v20jetdbl_general import close
    from v20jseven_path import check as assess
    from time import perf_counter
    start0=perf_counter()
    D,A=start()
    if part is not None:A={u:v for u,v in A.items()if v[part,0]}
    chk=assess(D,A,order)
    assert not chk['bad'],chk
    Z=mzv(7);C=Z.base
    for k,j in enumerate(order):
        L=Stage(D,order[k:])
        if verbose:print('stage',j,L.n,L.s,L.flags,len(A),round(perf_counter()-start0,2),flush=True)
        if k==4:break
        h=Set(D).lookup.get(L.x0)
        drop=h is None or all(t[h]>=0 for t in A)
        D,C=L.advance(C,Z,drop)
        A=fast(A,L)
    L.E=eye(L.dim);L.out=zero(L.dim,1)
    L.outconn={f:None for f in D if not deg(f)[j]}
    M=terminal(A,L)
    report={}
    V=close(L,C,Z,M,show=verbose,check=True,details=report)
    if details is not None:details.update(order=list(order),audit=chk,terminal=report)
    if verbose:print('raw',V,report,flush=True)
    return V

def compose(V):
    import sympy as sy
    from v20edgeH_exact import value
    from v20endFAtable import read
    H=value()
    assert not sy.expand(H-sy.sympify(read('v20edgeH.json')['value']))
    V=list(V)
    V[7]+=H
    b=sy.symbols('b')
    f=8*(1-2*b)/(1+b)*sy.exp(sum((2**n-(-1)**n)*sy.zeta(n)*b**n/n for n in range(2,5)))
    P=sy.series(f,b,0,5).removeO().expand()
    W={i-6:sy.expand(sum(V[k]*P.coeff(b,i-k)for k in range(3,i+1))) for i in range(3,8)}
    ref=read('v20edgemaster.json')['b']
    assert all(not sy.expand(W[int(k)]-sy.sympify(t))for k,t in ref.items())
    print('master',W,sy.N(W[1],45),flush=True)
    return W

def split(V,refresh=False):
    import sympy as sy
    path=results/'v20endFAstar_R.json'
    if refresh or not path.exists():
        R=integral(part=1)
        path.write_text(json.dumps(list(map(str,R)),indent=1)+'\n',encoding='utf8')
    else:R=list(map(sy.sympify,json.loads(path.read_text(encoding='utf8'))))
    assert not any(R[:6])
    return dict(one_over_b={k-6:str(sy.expand(x-y))for k,(x,y)in enumerate(zip(V,R,strict=True))},
                R={k-6:str(x)for k,x in enumerate(R)})

def save():
    import sympy as sy
    from v20edgeH_exact import value
    report=dict(scope='I_* including h1 from v20edgeH, b=-epsilon',maps=check())
    reports=[]
    first=None
    for order in ((2,1,0,3,4),(1,2,0,3,4)):
        entry={}
        V=integral(order,details=entry)
        reports.append(entry)
        if first is None:first=V
        else:assert all(not sy.expand(a-b)for a,b in zip(V,first,strict=True))
    W=compose(first)
    report.update(raw={k-6:str(z)for k,z in enumerate(first)},h1=str(value()),pieces=split(first,True),
                  b={k:str(z)for k,z in W.items()},
                  decimal={k:str(sy.N(z,45))for k,z in W.items()},orders=reports)
    (results/'v20endFAstar.json').write_text(json.dumps(report,indent=1,default=str)+'\n',encoding='utf8')
    return report
if __name__=='__main__':save()
