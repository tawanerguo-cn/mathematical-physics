"""W-regulated completion of a contracted 7,13 graph at x2=0."""
from v20endFAresW import *
from v20endFAJ7red import read as jread
from v20endFASred import read as sread
from v20jet4 import series
from v20endFAcollect import scale,b,B
from collections import defaultdict
from functools import lru_cache

@lru_cache(None)
def native():
    A=defaultdict(list)
    for idx,(I,J,T)in enumerate(series()):
        if tuple(I)!=(7,13):continue
        for c,j,x,d,n,q in T:A[c].append((j,x,d,Q(n,q),tuple(J)))
    return A
def records(c,kind):
    if kind=='native':
        yield from native()[c]
    elif kind in ('j7','gram'):
        for (I,p,J),T in (jread if kind=='j7'else sread)(c).items():
            if I!=(7,13):continue
            for j,x,d,w,_ in T:yield j,x,d,w,J
    elif kind in ('z','e'):
        from v20endFApoleang import records as angular
        for idx in (60,62,63):
            I,J,T=groups()[idx]
            for col,j,x,d,n,q in angular(idx,c,1):
                if (d[2]<0)!=(kind=='e'):continue
                yield j,x,d,Q(n,q),tuple(J)+(15,)*I.count(15)
    else:raise ValueError(kind)
def form(c,kind):
    R,S=ring().gens()[:2]
    D={}
    for f,n in ((R,4),(S,2),(1+R,-2),(1+S,0),(1+R+S,-8)):
        add(D,f,eye(1),n)
    K=Set(D)
    A={}
    count=0
    for j,x,d,w,J in records(c,kind):
        k=J.count(15)
        assert x[2]-sum(d)+1+k>=0
        if d[4]>=0 or x[2]-sum(d)+1+k:continue
        assert d[1]+d[3]==k+1 and d[4]==-1
        count+=1
        e=d[0]+d[2]
        p,u=K.product(((R,x[1]+2+e),(S,x[3]-k),(1+R,-1-k-e-J.count(7)),(1+S,-J.count(13)),(1+R+S,-5)))
        if u not in A:A[u]=Mat(7,1)
        A[u][j,0]+=p*w*(-1)**(e%2)
    return D,{k:v for k,v in A.items()if v},count
def value(c,kind):
    D,A,count=form(c,kind)
    pref=mult(gamma_ratio((-1,-2),(),6),[4*(-1)**j for j in range(7)])
    x,y=(action(D,A,path,mzv(6),6)for path in ((0,1),(1,0)))
    assert x==y
    return dict(records=count,b=dict(zip(range(-5,2),mult(pref,x))))
def allvalues(c):
    Q0={k:value(c,k)for k in ('z','e','native','j7','gram')}
    for k,v in Q0.items():print(c,k,v['records'],list(v['b'].values())[:5])
    w=lambda k:Q0[k]['b']
    t=sumv(w('z'),w('e'),w('native'), scale(w('j7'),1/(4+7*b)),scale(w('gram'),1/B))
    print(c,'total',t)
    return dict(parts=Q0,b=t)
if __name__=='__main__':
    import sys
    for c in map(int,sys.argv[1:]):
        v=allvalues(c)
        (results/f'v20endFAmixW_{c}.json').write_text(json.dumps(v,indent=1,default=str)+'\n',encoding='utf8')
