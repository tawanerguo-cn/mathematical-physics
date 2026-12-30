"""Coefficientwise checks of the N=1 partition, and both previously solved N=0 systems."""
from collections import Counter,defaultdict
from functools import reduce
import json
from flint import fmpq as Q,fmpq_poly as Poly,ctx
from v20rfeuler import records,source,partition,degree,guard
from v20rfour import results,ang

def polynomials(rows):
    u=defaultdict(Poly)
    for j,X,D,q,idx in rows:u[tuple(X),tuple(D),idx]+=Poly([0]*j+[q])
    return {k:v for k,v in u.items()if v}
def agree(a,b):
    for j in range(10):assert a[j]==b[j],(j,a,b)
def check(i,c):
    I,J,U=source(i,c)
    F=polynomials(U);D=partition(I,J,U)
    pair={j for j in range(4)if J[0]>>j&1}
    assert len(pair)==2 and len(pair&{0,1})==1
    pieces=Counter();counts=Counter();ind=Counter()
    for (H,p,M),rows in D.items():
        if not M:
            assert H==I and p==(0,3,4)
            kind='ring'
        else:
            e,=set((0,3,4))-set(p)
            mass,=(Counter(H)-Counter(I)).elements()
            assert mass in I and J==M
            kind=('T'if mass==13 else 'W')+('E'if e==0 else 'F')
            if mass==13:assert e==0
        tab={}
        for (X,d,t),P in polynomials(rows).items():
            assert t==i
            if M:
                x=list(X);v=list(d)
                for a in ang[e]:x[a]-=1
                v[e]-=1;x=tuple(x);v=tuple(v)
                assert degree(I,J,x)==degree(H,M,X)
                # Values for the Euler derivative of the added internal quadratic.
                mult=len(pair.intersection(ang[e]))-1
                Q0=Poly([mult])
            else:
                x,v=X,d
                assert degree(H,M,X)==degree(I,J,x)-1
                Q0=Poly([5-degree(I,J,x),8])
            h=sum(2+x[l]+int(l<2)for l in pair)-len(J)-len(I)
            ind[h]+=1
            agree(P*Poly([h,4]),F[x,v,t]*Q0)
            tab[x,v,t]=True
        assert set(tab)==set(F)
        pieces[kind]=len(rows)
    assert set(pieces)==({'ring','WE','WF','TE'}if 13 in I else {'ring','WE','WF'})
    return dict(idx=i,c=c,source=len(U),monomials=len(F),branches=dict(pieces),Euler_constants=dict(ind))

def previous():
    from v20cycleeuler import partition as old,keys,orient
    from v20jfull_energy import derive,cases
    audit=[]
    for m in (0,1):
        for c in ((0,1,2,4)if not m else (0,1,2)):
            J,U=orient(keys[m],c)
            G,H=old(keys[m],c)
            A=partition(keys[m][0],J,U)
            assert set(A)==set(H)
            for k,L in A.items():
                x=polynomials(L);y=polynomials(H[k])
                assert set(x)==set(y)
                for t in x:agree(x[t]*G,y[t])
            audit.append((U[0][-1],c,len(U)))
    for c in (0,1,2):
        U=cases(c)[((15,),(0,3,4),(5,))]
        V=derive(U)
        T=partition((15,),(5,),U)
        assert set(V)==set(T)
        for k,W in V.items():assert polynomials(W)==polynomials(T[k])
        audit.append((U[0][-1],c,len(U)))
    return audit

if __name__=='__main__':
    guard(900);ctx.cap=15;ctx.threads=1
    rows=[check(i,c)for i,c in records()]
    old=previous()
    out=dict(check='b^0..b^9 per monomial, signs from energy incidence. Includes the separate ring.',
             total=sum(r['source']for r in rows),cases=rows,previous=old)
    print('source',out['total'],old)
    (results/'v20rfeuler_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

