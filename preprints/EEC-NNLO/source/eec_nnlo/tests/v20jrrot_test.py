"""Independent checks of the JR triangles and their projection conventions."""
import json
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from mpmath import mp
import sympy as s
from flint import fmpq_poly as Poly

import v20jrrot as jr
from v20jrrot_kernel import kernel as load_kernel, weight_six

kernel=lru_cache(maxsize=3)(load_kernel)


def check_source():
    raw=defaultdict(Poly)
    keys=jr.families()
    assert len(keys)==len(set(keys))==134
    assert Counter(k[0] for k in keys)=={"FFF":24,"FFA":50,"FAA":60}
    for c,E,M,d in jr.rows():
        if (c,E,M) in keys:
            for k,z,w in jr.lower(E,M,d):
                raw[c,M,k]+=Poly([0]*z+[w])
    raw={k:v for k,v in raw.items() if v}
    tab={(c,M,k):p for c,M,k,p in jr.scalar_rows(jr.COLORS) if M in jr.CHAINS}
    assert raw==tab and len(raw)==10316
    return raw


def check_charts(keys):
    # Fixed generic points in Q. Include the true measured x_i*x_j and external denominators.
    cases={(core,X,Z) if M[1]==3 else (core[::-1],X[::-1],Z[::-1])
           for c,M,(core,k,X,Z,A,nu,eta) in keys}
    Q=jr.Q
    t,u,w,z=Q(7,15),Q(1,6),Q(5,9),Q(3,7)
    rho=1-t*u
    om=rho/(1-t)
    X0=((1-t)*w/rho,(1-t)*(1-w)/rho,t*(1-u)/rho)
    S0=(1-t,t*(1-z),t*z)
    for C,X,Z in cases:
        for j in range(3):
            target=jr.prod(v**k for v,k in zip(S0,C))
            for i in range(3):
                target*=X0[i]**(X[i]+int(i!=2-j))*(1-X0[i])**(-Z[i])
            ans=0
            for (p,q,f,x,y,r,h,k,n),flip in jr.charts(C,X,Z):
                pos=3-j if flip and j else j
                a=1-w if flip else w
                d=1-z if flip else z
                x+=int(pos!=2)
                y+=int(pos!=1)
                r+=int(pos!=0)
                ans+=t**(r+n)*(1-t)**(p+x+y-h-k)*(1-u)**r*rho**(-r-x-y+h+k)*a**x*(1-a)**y*(om-a)**(-h)*d**f*(1-d)**q
            assert ans==target,(C,X,Z,j,ans,target)
    print("external factors",3*len(cases),flush=True)


def value(f,x):
    def poly(P):
        return mp.fsum(mp.mpf(str(c))*x**i for i,c in enumerate(P.coeffs()))
    return poly(f.u)/poly(f.v)


def quadrature(keys):
    b=mp.mpf(3)/4
    t=mp.mpf('0.47')
    u=mp.mpf('0.13')
    r=t*(1-u)/(1-t*u)
    X,W=mp.gauss_quadrature(86,'legendre')
    pts=[(((l+1)/2)**4,2*w*((l+1)/2)**3) for l,w in zip(X,W)]
    def avg(fun):
        return mp.fsum(w*fun(z) for z,w in pts)
    def f(v):
        return (1-t*v)**b
    def H(v):
        return mp.hyp2f1(1,b,1+2*b,1-r*v)
    B=[1,f(1),H(1)*f(1),-b*t*avg(lambda v:H(v)*f(v)/(1-t*v)),
       -b*r*avg(lambda v:H(v)*f(v)/(1-r*v)),-b*r*avg(lambda v:f(v)/(1-r*v))]
    def evaluate(D):
        return mp.fsum(value(w,b)*B[k]*mp.fprod(v**i for i,v in zip(p,(t,1-t,u,1-u,1-t*u))) for (p,k),w in D.items())
    cases=set()
    for c,M,(core,k,x,z,A,nu,eta) in keys:
        cases.add((M,A,nu if M[1]==3 else nu[::-1],eta))
    error=mp.zero
    for M,A,nu,eta in sorted(cases):
        d=A-b
        a=1+nu[0]-d
        h=2+nu[1]+nu[2]-d
        power=sum(eta)+len(eta)
        def direct(v):
            y=v**nu[1]*(1-v)**nu[2]*(1-t*v)**(-d)
            if M[1]==1:
                return y*(1-r*v)**(-power)
            return y*mp.hyp2f1(power,h,a+h,1-r*v)
        g,G,L=jr.loop(M,A,nu,eta)
        full_h=h-power if M[1]==1 else h
        got=value(g,b)*mp.gamma(1-b)*mp.gamma(1+b)**2/mp.gamma(1+2*b)
        assert abs(got-mp.gamma(d)*mp.beta(a,full_h))<mp.mpf('1e-40')
        target=avg(direct)
        diff=abs(evaluate(L)-target)
        assert diff<mp.mpf('1e-26'),(M,A,nu,eta,diff)
        error=max(error,diff)
    print('lambda',len(cases),mp.nstr(error,6))
    w=mp.mpf('0.52')
    m=u+w-2*u*w
    d=2*mp.sqrt(u*(1-u)*w*(1-w))
    p=b-mp.mpf('.5')
    X,W=mp.gauss_quadrature(110,'jacobi',p,p)
    @lru_cache(None)
    def angular(a,c):
        return mp.fsum(y*(m+d*x)**a*(1-m-d*x)**c for y,x in zip(W,X))/mp.beta(mp.mpf('.5'),b+mp.mpf('.5'))
    pairs={(idx[2],idx[1]) for color in jr.COLORS for M,A,nu,eta,idx,v in jr.records(color)}
    error=mp.zero
    for j in range(3):
        a,c,*_=jr.slope_i(j)
        a*=b
        c*=b
        Y=[angular(a,c),(u-w)*angular(a-1,c),(1-u-w)*angular(a,c-1)]
        for f,q in pairs:
            z=mp.fsum(value(v,b)*u**i*w**k*(u-w)**h*(1-u-w)**l*Y[n]
                      for (i,k,h,l,n),v in jr.angular(j,f,q).items())
            target=angular(a+f,c+q)
            diff=abs(z-target)
            assert diff<mp.mpf('1e-24'),(j,f,q,target,z,diff)
            error=max(error,diff)
    print('conditional angles',len(pairs)*3,mp.nstr(error,6))


def check_spurious_poles():
    """Retain extra formal simple poles at the internal roots. They must cancel."""
    powers={(idx[3],idx[4],idx[6]) for color in jr.COLORS
            for M,A,nu,eta,idx,v in jr.records(color) if idx[2]==-2}
    for j in range(3):
        E=jr.IEuler(j)
        d=E.U[0].rows
        # Only residue components 1 at w=u and 2 at w=1-u are in the system.
        E.Y=[s.zeros(d,2*d) for _ in range(5)]
        for i in (2,3):
            for k in range(d):
                if k!=i-1:
                    E.Y[i][k,(i-2)*d+k]=1
        for x,y,h in powers:
            R={}
            for (i,k,h0,h1,l),a in jr.double_pole(j).items():
                u=jr.cv(a/jr.b**3)
                w=(x+k+int(j!=2),y+int(j!=1),h0,h1,-h)
                for (z,p),t in E.reduce(w,l).items():
                    e=jr.add(p,(0,0,i,0,0,0,0))
                    jr.addterm(R,(e,z,()),t*u)
            left=jr.compact(R,1)
            assert not any(v.length() for v in left.values()),(j,x,y,h,left)
        E.clear()
    print("extra simple-pole tests",3*len(powers),flush=True)


def reference():
    """FFf reference uses a different order of the angular integrations."""
    rec=list(jr.records("FFf"))
    for tag,n in (("rotate",3),("eik",4)):
        rows=[v for v in rec if len(v[0])==n]
        parts=[]
        for j in range(3):
            E=jr.IEuler(j)
            D=jr.reduce_terms(E,jr.weights(j,rows))
            parts.append(jr.evaluate(D,kernel(j)))
            E.clear()
        new=jr.merge(*parts)
        old=json.loads((jr.results/f"v20rvjet_exact_{tag}.json").read_text(encoding="utf-8"))
        diff={i:s.expand(z-s.sympify(old.get(str(i),0))) for i,z in new.items()}
        assert not any(diff.values()),(tag,diff)
        print("FFf",tag,"agrees from b^-6 through b^1",flush=True)


def numeric():
    """Compare only the common families with a direct finite-b calculation."""
    sample=defaultdict(lambda:defaultdict(Poly))
    families=Counter()
    for c,E,M,raw in jr.rows():
        if c not in ("FFA","FAA") or M not in jr.CHAINS or len(M)!=3:
            continue
        if set(E)-({3,7,11} if M[1]==3 else {6,7,14}):
            continue
        label=(c, "X_0_3_7" if max(E)>7 else "I_0_3_7")
        families[label]+=1
        for (core,k,X,Z,A,nu,eta),d,w in jr.lower(E,M,raw):
            if M[1]==1:
                core,X,Z,nu=core[::-1],X[::-1],Z[::-1],nu[::-1]
            for idx,_ in jr.charts(core,X,Z):
                sample[label][M,A,nu,eta,idx]+=Poly([0]*d+[w])
    ref=json.loads((jr.results/"v20rvjet_rotate.json").read_text(encoding="utf-8"))["values"]
    answers=defaultdict(list)
    for j in range(3):
        E=jr.IEuler(j)
        K=kernel(j)
        for key,tab in sample.items():
            rows=[(*i,jr.scalar(w)) for i,w in tab.items() if w]
            D=jr.reduce_terms(E,jr.weights(j,rows))
            answers[key].append(jr.evaluate(D,K))
        E.clear()
    for key,part in answers.items():
        c,tag=key
        ans=jr.merge(*part)
        error=max(abs((s.N(ans[i],45)-s.Float(z,45))) for i,z in zip(range(-6,2),ref[tag][c]))
        print(key,families[key],"families independent finite-b absolute difference",float(error),flush=True)
        assert error<s.Float("1e-12")


def check_table():
    table=json.loads(jr.TARGET.read_text(encoding="utf-8"))
    assert table["families"]==json.loads(json.dumps(jr.families()))
    assert set(table["A3_RV_b"])==set(jr.COLORS)
    recomputed=jr.run(refresh=False)
    for c,V in recomputed.items():
        assert all(s.expand(z-s.sympify(table["A3_RV_b"][c][str(i)]))==0 for i,z in V.items())


if __name__=="__main__":
    with mp.workdps(50):
        keys=check_source()
        check_charts(keys)
        quadrature(keys)
    check_spurious_poles()
    if "--reference" in sys.argv:
        reference()
    if "--numeric" in sys.argv:
        numeric()
    if "--table" in sys.argv:
        check_table()
    if "--kernel" in sys.argv:
        for j in range(3):
            K=kernel(j)
            assert weight_six(j,5)==K[5]
    print("JR checks passed")
