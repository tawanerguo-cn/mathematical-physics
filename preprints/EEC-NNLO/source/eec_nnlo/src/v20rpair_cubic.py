"""All supports admit an affine D and a cubic x(1-x) D T Phi/X.

x is a projective spectator angle, not the Mellin expansion variable.
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from itertools import permutations
from collections import Counter
from v20rpair_faces import minors
from v20input import results
from flint import fmpq as Q
from math import prod,comb
import json,sys
def dirty(E,m):
    return (m in E and m+3 in E)or(m+1 in E and m+2 in E)
def pair(S,i):return sum(1<<j for j in S if j!=i)
def frame(E):
    active={v&28 for v in E if v&28 in (12,20,24)}
    assert len(active)<=2
    candidates=[]
    for alt in (False,True):
        for i,j,k in permutations((2,3,4)):
            if i==2 or alt and k==2:continue
            a,b=(1<<k)+(1<<i),(1<<k)+(1<<j)
            if not active<={a,b}:continue
            if alt:
                if a in active and dirty(E,b):continue
            else:
                if b in active and dirty(E,a):continue
            r=1<<(k if k!=2 else j)
            second=bool(r+3 in E or (r+1 in E and r+2 in E))
            candidates.append((second,alt,b not in active,i,j,k))
    if not candidates:raise ValueError(E)
    _,alt,_,i,j,k=min(candidates)
    return alt,i,j,k
def second(E,fr):
    _,i,j,k=fr
    r=1<<(k if k!=2 else j)
    return bool(r+3 in E or (r+1 in E and r+2 in E))
def coordinates(fr,x,y,Y):
    alt,i,j,k=fr
    if alt:
        assert (i,j,k)==(4,2,3) and 15 in Y and 24 in Y and 27 in Y
        A=sum(z for m,z in Y.items()if m&28==24)
        B=Y[15]
        # A shift of the log-odds of the unmeasured spectator.
        x0=(1+A)*(1+B+A-Y[24])/(B*Y[24])
        assert x0>1
        y=y*(x0-x)/(x0-x*y)
    h=y+x*(1-y)
    u=y;v=x*(1-y)/h;r=(1-x)*y*(1-y)/h
    return {i:u,j:v,k:r}
def compact(fr,x,y,Y):
    alt,i,j,k=fr
    a,b=(1<<k)+(1<<i),(1<<k)+(1<<j)
    G=coordinates(fr,x,y,Y)
    t={d:sum(G[p] for p in G if d>>p&1)for d in (4,8,16,12,20,24,28)}
    mass=lambda d:sum((z for e,z in Y.items()if (e&28)==d),Q(0))
    A,B,h=mass(a),mass(b),1+mass(28)
    phi=x
    det=(h+A)*(h+B)-A*B*phi
    def side(mask):
        K=[e for e in Y if e&mask and e!=3]
        u=sum((Y[e]for e in K),Q(0))
        return u,{p:sum((Y[e]/t[e&28]for e in K if e>>p&1),Q(0))-u for p in G}
    u,U=side(1);v,V=side(2)
    T=(1+u)*(1+v)
    p=sum((z/t[(e&28)or 4]for e,z in Y.items()if e&3==3),Q(0))
    d=det*(p+u*v)+h*sum(G[m]*U[m]*V[m]for m in G)
    d+=A*G[j]/t[a]*U[j]*V[j]+B*G[i]/t[b]*U[i]*V[i]
    return det,T,x*(1-x)*d
def shear(fr,x,y,Y):
    assert fr==(False,4,2,3)
    u,v=(7,11)if 7 in Y else (5,9)
    z=x/(y+x*(1-y))
    W=Y.copy()
    W[u]+=z*Y[v];W[v]-=z*Y[v]
    return W
def independent(fr,x,y,Y,P):
    G=coordinates(fr,x,y,Y)
    X=G[2]/(1-G[2]);s=G[3]/(1-G[2])
    c=[X,s]
    for m in Y:
        den=sum(G[j]for j in (3,4)if m>>j&1)
        w=Y[m] if m<8 or not m&4 else Y[m]*den/(den+G[2])
        c.append(w)
    c+=[Q(0)]*(8-len(c))
    def evaluate(H):
        return sum(Q(z)*prod(t**int(n)for t,n in zip(c,e)if n)for e,z in H.terms())
    D,N,T=(evaluate(f)/(s*(1-s))**d for f,d in zip(P,(1,3,2)))
    return D,T,x*(1-x)*N/G[2]
def run():
    motifs=json.loads((results/'v20rpair_faces.json').read_text())['rows']
    stats=Counter();splits=Counter();degree=Counter();checks=0;obstruction=[];reduced=Counter()
    for E,cols,_ in motifs:
        E=tuple(E);fr=frame(E)
        pairs={m&28 for m in E if m&28 in (12,20,24)}
        stats[len(pairs),sum(dirty(E,m)for m in pairs)]+=1
        splits[int(fr[0]),int(fr[-1]==2)]+=1
        H=minors(E)
        Y={e:Q(2+((11*e+3*i)%19),5+i)for i,e in enumerate(E)}
        y=Q(5,13)
        pts=[Q(r,8)for r in range(1,8)]
        vals=[compact(fr,x,y,Y)for x in pts]
        for i in (0,3,6):
            o=independent(fr,pts[i],y,Y,H)
            assert vals[i]==o,(E,fr,vals[i],o)
            checks+=3
        transformed=vals
        if second(E,fr):
            obstruction.append(E)
            transformed=[]
            for z in pts:
                Q0=shear(fr,z,y,Y)
                V=compact(fr,z,y,Q0)
                assert V==independent(fr,z,y,Q0,H)
                checks+=3
                transformed.append(V)
        R=[z[2]/(x if fr[-1]==2 else 1-x)for x,z in zip(pts,transformed)]
        t=-1
        while any(R):
            R=[b-a for a,b in zip(R,R[1:])];t+=1
        assert t<=2,(E,fr,t)
        reduced[t]+=1
        for j,m in enumerate((1,0,3)):
            v=[row[j]for row in vals];k=-1
            while any(v):
                k+=1;v=[b-a for a,b in zip(v,v[1:])]
            assert k<=m,(E,fr,j,k)
            if j==2:degree[k]+=1
    S=dict(supports=len(motifs),identities=checks,
           incidence={str(k):v for k,v in stats.items()},charts={str(k):v for k,v in splits.items()},
           sample_degrees=degree,reduced_degrees=reduced,sheared_supports=obstruction)
    print(S)
    (results/'v20rpair_cubic.json').write_text(json.dumps(S,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
