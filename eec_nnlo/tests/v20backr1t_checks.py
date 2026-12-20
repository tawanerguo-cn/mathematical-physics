"""Independent tests of the fixed-angle source, the full simplex IBP and the two periods."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_hpl import *
import numpy as np
from itertools import permutations
from v20rvjet_rat import poch
def at(P0,T):
    return P0.u(T)/P0.v(T)
def dirichlet(W):
    m=W.context().nvars()-3
    return sum((u*Q(prod(factorial(int(e))for e in w[3:]),factorial(m-1+int(sum(w))))for w,u in W.terms()),Q(0))
def fixed(P0,X,Y,B0):
    C=P0.context()
    return P0.compose(*(C.constant(x)for x in (X,Y,B0)),*C.gens()[3:])
def ibp_integral(path,X,Y,B0):
    data={};nrows=0
    for _,c,_,M,L,p,V in iter_raw(path):
        assert B0>=L
        nrows+=1
        for x,y in ((X,Y),(Y,X)):
            k=c,M,L,x,y
            w=prod(v**s for v,s in zip((x,y,1-x,1-y),p))
            T=fixed(V,x,y,B0)*w
            if k in data:T+=data[k]
            data[k]=T
    out=defaultdict(Q)
    for (c,M,L,x,y),V in data.items():
        F0=base(M)[3];A=fixed(F0,x,y,B0)
        out[c]+=at(poch(L,-1),B0)*dirichlet(V*A**(B0-L))/2
    return nrows,out
def source_test(ids=(129,161,413,650,702,837,900),B0=5):
    # The unexpanded polynomial F^integer and all 11 masses evaluated in Q[t].
    X=Q(2,5);Y=Q(3,7);A=1-X;D=1-Y
    expected=defaultdict(Q);computed=defaultdict(Q)
    U={n:tuple(Q(i+1,n*(n+1)//2)for i in range(n))for n in range(2,6)}
    for i,c,sd,M,L,p,V in iter_raw(rawpath):
        if i not in ids:continue
        F0=base(M)[3]
        point=(X,Y,B0)+U[len(M)]
        W=prod(v**s for v,s in zip((X,Y,A,D),p))
        computed[i,c,sd]+=W*V(*point)*at(poch(L,-1),B0)*F0(*point)**(B0-L)
    count=0
    for i in ids:
        f=family('RV',i)
        N=len(f.M);u=U[N]
        for sd in (0,1):
            t=P([sd,1-2*sd])
            M0=[P([0])for _ in range(16)]
            for m,v in {3:A*D,5:A*Y*(1-t),9:A*Y*t,6:D*X*t,10:D*X*(1-t),12:X*Y,
                        7:A*(1-t)+D*t,11:A*t+D*(1-t),13:Y,14:X,15:Q(1)}.items():M0[m]=P([v])if isinstance(v,Q)else v
            den=prod((M0[m]for m in f.e),start=P([1]))
            k=next(h for h,q in enumerate(den.coeffs())if q)
            if not k:continue
            F0=sum((u[l]*u[j]*M0[f.M[l]^f.M[j]]for l,j in combinations(range(N),2)),P([]))
            if not F0[0]:continue
            seq=tuple(M0[m]for m in (3,5,9,6,10,12))
            @cache
            def monomial(a):
                return prod((x**e for x,e in zip(seq,a)if e),start=P([1]))
            for c in set(t[-1]for t in f.rows):
                acc=defaultdict(Q)
                for _,j,m,v,d,w in f.loop_terms(c):
                    L=N-2-(d-sum(v))//2
                    acc[m,L]+=w*B0**j*prod(t**a for t,a in zip(u,v))
                    count+=1
                pol=sum((monomial(m)*w*F0**(B0-L)*at(poch(L,-1),B0)for(m,L),w in acc.items()),P([]))
                expected[i,c,sd]=(Series(pol.coeffs(),prec=k)/Series(den.coeffs()[k:],prec=k))[k-1]*(A*D)**2
            monomial.cache_clear()
    assert nz(computed)==nz(expected),(nz(computed),nz(expected))
    raw_loop.cache_clear();gc.collect()
    return dict(ids=list(ids),rows=count,incidences=len(expected),nonzero=len(nz(computed)))
def periods():
    out={}
    for code in ('f','g'):
        for p,q in ((0,0),(2,1),(2,2)):
            L=Counter()
            for (a,n,i,j),r0 in pfX(p,0,1).items():
                for (e,f,w,h),c in baseX(code,a,n).items():
                    for v,u in integrateY(e+i+q,f+j,w,h).items():L[v]+=r0*c*u
            out[code,p,q]=sp.expand(sum(sp.Rational(r)*endpoint(w)for w,r in L.items()))
    return out
def gauss(n):
    # Direct positive 4-dimensional integral, six orderings of the simplex.
    z,w=np.polynomial.legendre.leggauss(n)
    z=.5*(z+1);w=w*.5
    h=z**5+(1-z)**5
    w=w*5*z**4*(1-z)**4/h**2;z=z**5/h;v=(1-.5*(1+np.polynomial.legendre.leggauss(n)[0]))**5/h
    x=z[:,None,None];a=v[:,None,None]
    y=z[None,:,None];d=v[None,:,None];u=z[None,None,:]
    W=w[:,None,None]*w[None,:,None]*w[None,None,:]
    P0=np.zeros((n,n));P1=np.zeros((n,n))
    for t,q in zip(z,w):
        H=1+u+u*t
        for r0,r1,r2 in permutations((a*d,x*y,1.0)):
            S=r0+t*r1+u*t*r2
            wt=q*W/(H*S)
            P0+=np.sum(wt,axis=2)
            P1+=np.sum(wt*np.log(u*S/H**2),axis=2)
    return {(code,p,q):float(np.sum(V*(z[:,None]**p)*(z[None,:]**q)))for code,V in (('f',P0),('g',P1))for p,q in ((0,0),(2,1),(2,2))}
def qcheck():
    E=periods();T=[]
    for n in (24,40,56):
        V=gauss(n)
        T.append([n,max(abs(float(E[k])-V[k])for k in E)])
    print('moments',E,T,flush=True)
    assert T[-1][1]<1e-8
    return dict(compare=T,exact=[[c,i,j,str(v)]for (c,i,j),v in E.items()])
def main():
    q=qcheck()
    t0=time.monotonic()
    x,y=Q(2,5),Q(3,7);B0=5
    n,A=ibp_integral(rawpath,x,y,B0)
    m,C=ibp_integral(ibppath,x,y,B0)
    assert nz(A)==nz(C)
    print('simplex',n,m,round(time.monotonic()-t0,3),usage(),flush=True)
    t=source_test()
    print('source',t,round(time.monotonic()-t0,3),usage(),flush=True)
    payload=dict(periods=q,ibp=dict(raw=n,reduced=m,X=str(x),Y=str(y),b=B0,
              exact=[[c,str(v)]for c,v in sorted(A.items())]),source=t)
    (results/'v20backr1t_checks.json').write_text(json.dumps(payload,indent=1),encoding='utf8')
if __name__=='__main__':main()
