"""Three raw monomials with only a D23^-1 pair pole, both projected by
the general algorithms and integrated independently in detector coordinates.
"""
import sympy as s
from v20jettwin_ang import group,results
from v20jettwin_exact import periods,expgen,mult
from itertools import product
from collections import defaultdict
import json,gzip
from time import perf_counter
from math import factorial
import numpy as np
from scipy.special import spence
import mpmath as mp

CASES={105:[0,-1,0,0],106:[0,0,0,0],107:[1,0,0,0]}
def one(i):
    X=CASES[i];D=[0,0,0,0,-1]
    J,T=group(i)
    assert any((x==X and d==D)for a,j,x,d,p,q in T)
    return J,[[99,0,X,D,1,1]]

def solve(i,G):
    import v20jettwin_ang as a
    import v20jettwin_rational as r
    import v20jettwin_fraction as f
    import v20jettwin_107ang as u
    from v20jettwin_reduce import Reduce
    import v20jettwin_exact as t
    import v20jettwin_106exact as z
    a.group=r.group=f.group=u.group=one
    N=5 if i==105 else 6
    P=expgen((lambda j:2*(-4)**j-(-1)**j-(-2)**j-(-8)**j)if i==105 else (lambda j:-(-1)**j-(-2)**j),N)
    for m in ((1,2,8)if i==105 else (1,2)):P=mult(P,[(-m)**j for j in range(N+1)])
    coeff=[s.S.Zero]*(N+1)
    if i<107:
        R=Reduce(N+1,i);M=R.Y[-1][0].nrows()
        L=r.canon()if i==105 else f.canon106()
        rows=[((c,g,l),p,[(tuple(map(int,m)),v)for m,v in w.terms()])for c,g,l,p,w in L]
        for k in range(3):
            H=R.process(k,rows)
            if k==1:H=R.project(H)
            if k<2:rows=R.pack_level(k+1,H)
        S=(t if i==105 else z).transport(G,N)
        for (c,g,k),d in H.items():
            for j,w in enumerate(d[()].coeffs()):
                if w:
                    for n in range(N+1-j):coeff[n+j]+=s.Rational(str(w))*S[k//M][n][k%M]
    else:
        from v20jettwin_107rational import canon107,convert
        from v20jettwin_107reduce import Level
        from v20jettwin_107t import save
        from v20jettwin_107project import project
        from v20jettwin_107words import products
        from v20jettwin_107exact import pack
        rows=[(l,*convert(p,w))for c,l,p,w in canon107()]
        for m in range(2):
            inputs=[(l,p,[(tuple(map(int,k)),v)for k,v in w.terms()])for l,p,w in rows]
            rows=list(Level(m).run(inputs))
        with gzip.open(results/'v20jettwin_107_t99.jsonl.gz','wt',encoding='utf-8')as fp:
            for l,p,w in rows:
                fp.write(json.dumps([int(l),list(map(int,p)),[[list(map(int,k)),str(v)]for k,v in w.terms()]],separators=(',',':'))+'\n')
        save(99);T=[[k,d,v]for k,(d,v)in project((99,)).items()]
        vals=pack(G,N,[[c,n,key,w,str(v)]for c,n,key,w,v in products(T)])
        D=[[]for _ in range(N+1)]
        for (c,n,w,g),v in vals.items():
            if any(j>=3 for j in w):p=s.Symbol('W'+''.join(map(str,w)))
            else:p=G(tuple((0,1,-1)[j]for j in w))
            D[n].append(g*p*s.Rational(str(v)))
        coeff=[s.Add(*r)for r in D]
    return mult([8*x for x in P],coeff)

def grid(m):
    t=np.arange(-int(3.1*m),int(3.1*m)+1)/m
    a=np.pi*np.sinh(t)
    x=1/(1+np.exp(-a));y=1/(1+np.exp(a))
    return x,y,np.pi*np.cosh(t)*x*y/m
def li3(a,L):
    # Use the classical series away from 1 and the regular expansion in L=-log a near 1.
    f=np.zeros_like(a);mask=a<0.5
    z=a[mask];p=0
    for j in reversed(range(1,65)):p=z*(j**(-3)+p)
    f[mask]=p
    y=L[~mask];p=0
    for j in reversed(range(3,26)):p=float(mp.zeta(3-j))/factorial(j)-y*p
    f[~mask]=float(mp.zeta(3))-np.pi**2/6*y+y*y*(0.75-0.5*np.log(np.maximum(y,1e-120))-y*p)
    return f
def direct(i,n):
    # x=v/(1+u), y=ux covers x>=y. A second sector exchanges x and y.
    a,d,_,_=CASES[i];a+=1;d+=1
    u,uu,wu=grid(n);v,r,wv=[x[:,None]for x in grid(n)]
    x=v/(1+u);y=x*u;X=(u+r)/(1+u);Y=(1+u*r)/(1+u)
    eta=np.minimum(1,u*Y/X)
    L=np.log1p(uu*(1+u)*r/(u*(1+u*r)))
    J=L*(np.pi**2/6+spence(1-eta))+2*(li3(eta,L)-float(mp.zeta(3)))
    R=3*np.log(x*y)+4*np.log(r)-np.log(x*X)
    F=[1,L/2,-L**2/4,L**3/12+3*J]
    p=i>=106;k=i>=107
    V=wu*wv*v/(1+u)**2*r*(x**a*y**d/(Y**int(p)*X**int(k))+y**a*x**d/(X**int(p)*Y**int(k)))
    H=[np.sum(V*sum(F[j]*R**(m-j)/factorial(m-j)for j in range(m+1)))for m in range(4)]
    A=expgen(lambda t:(-1)**t+2**t+(-2)**t-(-4)**t,3)
    for z in (2,s.Rational(2,3)):A=mult(A,[(-z)**j for j in range(4)])
    return [float(s.N(x))for x in mult([s.Rational(4,3)*e for e in A],H)]
def run():
    import sys
    tic=perf_counter();path=results/'v20jettwin_check.json'
    G=periods(6);out={int(k):v for k,v in json.loads(path.read_text(encoding='utf8')).items()} if sys.argv[1:]and path.is_file()else {}
    for i in CASES:
        if sys.argv[1:] and str(i) not in sys.argv[1:]:continue
        row=solve(i,G);print(i,'exact',row,round(perf_counter()-tic,2),flush=True)
        assert not any(row[:-4])
        dec=[float(s.N(x,24))for x in row[-4:]]
        values=[];errors=[]
        for j in (12,20,32):
            z=direct(i,j);values.append(z)
            errors.append([abs(u-v)/(1+abs(u))for u,v in zip(dec,z)])
        print('check',i,dec,values[-1],errors[-1],flush=True)
        out[i]=dict(X=CASES[i],D=[0,0,0,0,-1],exact=list(map(str,row)),numbers=dec,independent=values,errors=errors)
        (results/'v20jettwin_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
