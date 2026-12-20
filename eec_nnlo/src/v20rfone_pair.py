"""N-th four-particle coefficients without internal 3- or 4-body propagator."""
from v20rfone_data import *
from v20rfone_gauss import *
from v20jetpair import add
from v20jetpair_exact import gamma_ratio,angular
from v20input import colors
from collections import Counter
@lru_cache(None)
def ang(D):
    if not paired(D):return 0,R()
    u,v,e,f,m=D
    if m==-1:
        if v==e==-1 and min(u,f)>=0:u,v,e,f=v,u,f,e
        assert u==f==-1 and min(e,v)>=0,D
        # Serial chain. The two missing-edge numerators give Dirichlet moments.
        z=R(1)
        if e+v:z=R(Q(1,3))*rising(1+b,max(e-1,0))*rising(1+b,max(v-1,0))/rising(1+3*b,e+v-1)
        if e*v:z*=b
        return 3,z
    assert m>=0 and u==v==e==f==-1,D
    return 4,R(1)if not m else Q((-1)**m,2)*rising(1+b,m-1)/rising(1+2*b,m-1)

@lru_cache(None)
def split(J,T):
    t=[(v,2) for v in T]
    fac=[]
    masks=sorted(set(J))
    if masks==[5,13]:
        a,d,c,f=t
        return ((a,c),(add(a,c,shift=-J.count(5)),f),(add(a,c,f,shift=-len(J)),d)),None
    if masks==[5,12,14]:
        a,d,c,f=t
        l=J.count(12);r=J.count(14)
        return (),(*add(d,f),*c,((*add(d,c,f,shift=-l-r),*a,J.count(5)),(*d,*f,l)))
    if masks==[5,12,13]:masks=masks[:2]
    X,Y=masks
    if J.count(X)>J.count(Y):X,Y=Y,X
    def part(m):
        s=[t[i]for i in range(4)if (m>>i)&1]
        if len(s)==2:fac.append(tuple(s))
        assert len(s)<=2
        return add(*s) if s else None
    a,d,c,f=part(X&~Y),part(Y&~X),part(X&Y),part(15^(X|Y))
    if f:fac.append((add(a,d,c,shift=-len(J)),f))
    assert len(fac)==1
    g=(*add(d,c,shift=-J.count(Y)),*a,J.count(X))
    return tuple(fac),(*d,*c,(g,))

@lru_cache(None)
def energy(J,T):
    fac,h=split(J,T)
    P=R(1);A=[];B=[]
    for (i,p),(j,q) in fac:
        P*=beta(i,p,j,q);A.extend((p,q));B.append(p+q)
    if h:
        for i,p,j,q,k in h[-1]:
            A.extend((p,q));B.append(p+q)
        factors=expand(*h)
    else:factors={None:R(1)}
    return (tuple(sorted(A)),tuple(sorted(B))),{k:v*P for k,v in factors.items()if v}

def evaluate(inputs,n=5):
    groups=defaultdict(lambda:defaultdict(Z))
    count=Counter()
    for i,I,J,P in inputs:
        if I:continue
        for c,k,X,D,m,d in P:
            t,v=ang(tuple(D))
            count[c,t]+=1
            if not t:continue
            T=tuple(a+2+(j<2)for j,a in enumerate(X))
            pre,L=energy(J,T)
            g=groups[i,t,c,pre]
            val=v*Q(m,d)*b**k
            for key,R0 in L.items():g[key]+=R0*val
    out=defaultdict(lambda:[sy.S.Zero]*(n+1))
    for (i,t,c,(A,B)),v in groups.items():
        row=mult(mult(angular(t)[:n+1],gamma_ratio(A,B)[:n+1]),terms(v,n))
        X=out[i,t,c]
        for j,y in enumerate(row):X[j]+=y
    S={c:[sy.expand(sum((w[l]for (i,p,col),w in out.items()if col==c),sy.S.Zero))for l in range(n+1)]for c in range(len(colors))}
    return out,S,sorted((c,t,j)for (c,t),j in count.items())
def reference():
    from v20jet4 import series
    def base():
        for i,(I,J,P) in enumerate(series()):yield i,tuple(I),tuple(J),P
    A,U,count=evaluate(base(),6)
    H=json.loads((results/'v20jetpair.json').read_text(encoding='utf8'))
    M={tuple(J):i for i,I,J,P in base() if not I}
    B={(M[tuple(J)],k,colors.index(c)):list(map(sy.sympify,V)) for J,k,c,V in H['terms']}
    for key in sorted(set(A)|set(B)):
        diff=[sy.expand(x-y)for x,y in zip(A.get(key,[0]*7),B.get(key,[0]*7))]
        assert not any(diff),(key,diff)
    return dict(groups=len(B),exact=True,counts=count)
if __name__=='__main__':
    ref=reference();print(ref,flush=True)
    A,U,count=evaluate(source())
    print(U,flush=True)
    (results/'v20rfone_pair.json').write_text(json.dumps(dict(N=1,reference=ref,counts=count,powers=list(range(-5,1)),b=U,
        by_group=[[i,t,c,v]for (i,t,c),v in A.items()]),default=str,indent=1)+'\n',encoding='utf8')

