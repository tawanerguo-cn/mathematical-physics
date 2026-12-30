"""Additional eight native four-collinear forest types with J containing 11 or 13."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from v20rfseven_rows import read,manifest,results
import json

names=('e01_j13','e01_j9_11','e01_j9_13','e12_j11','e12_j13','e12_j9_11','e12_j9_13','e23_j11')
def gg(p,K):
    return ''.join(map(str,p))+'_'+str(K)

def split():
    info=manifest(1)['groups']
    groups=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
    counts=defaultdict(Counter)
    def ins(p,c,j,a,J,x,d):
        if not a:return
        assert len(J)>=1
        if len(set(J))==1:
            groups[gg(p,J[0])][c][j,J,x,d]+=a
            return
        u,v=sorted(set(J))
        assert u==9 and v in (11,13)
        t=(v^u).bit_length()-1
        Z=(*x[:t],x[t]-1,*x[t+1:])
        for f,k in ((1,v),(-1,u)):
            T=list(J);T.remove(k)
            ins(p,c,j,f*a,tuple(T),Z,d)
    for name in names:
        p=tuple(info[name]['p'])
        for i,I,J,c,L in read(name,1):
            assert I==(7,15)
            counts[name][c]+=len(L)
            for j,x,d,n,v,rho in L:
                assert rho==0
                ins(p,c,j,Q(n,v),J,tuple(x),tuple(d))
    assert sum(sum(t.values())for t in counts.values())==15993
    return counts,{k:{c:{u:w for u,w in V.items()if w}for c,V in T.items()}for k,T in groups.items()}

def dependence(G):
    basis={};relations={}
    for c in sorted(G,key=lambda i:len(G[i])):
        T=G[c].copy();r={c:Q(1)}
        for a,(y,v)in basis.items():
            g=T.get(a)
            if not g:continue
            for k,w in y.items():T[k]=T.get(k,0)-g*w
            for i,w in v.items():r[i]=r.get(i,0)-g*w
        T={k:w for k,w in T.items()if w}
        if not T:
            assert r[c]==1
            relations[c]={i:-w for i,w in r.items()if i!=c and w}
        else:
            a,g=next(iter(T.items()))
            basis[a]=({k:w/g for k,w in T.items()},{i:w/g for i,w in r.items()})
    return relations

def orientation(groups):
    # Exchange measured labels to combine 01,11 with 23,11.
    def reflect(key):
        j,J,x,d=key
        assert set(J)=={11}
        return j,J,(x[1],x[0],x[2],x[3]),(d[2],d[3],d[0],d[1],d[4])
    for c,L in groups.pop('01_11').items():
        T=groups['23_11'][c]
        for key,w in L.items():
            y=reflect(key)
            T[y]=T.get(y,0)+w
        groups['23_11'][c]={k:v for k,v in T.items()if v}
    return groups

def pattern(group):
    a,b=group.split('_')
    return tuple(map(int,a)),int(b)

def make_input(T):
    from v20rfseven import Rat,Q as q,ctx
    ctx.cap=15
    r=defaultdict(Rat)
    for (j,J,x,d),w in T.items():r[(7,15),J,x,d,0]+=Rat([0]*j+[q(w.numerator,w.denominator)])
    return r
def star(group,T):
    from v20rfseven import Chart,paths,check
    p,K=pattern(group)
    R=Chart(p,(K,))
    D,E,var=R.lean(R.expression(make_input(T)))
    P=paths(D,var)
    return D,E,P
def survey():
    from v20rfseven import check,pp,Set
    c,g=split()
    for k,v in sorted(orientation(g).items()):
        print(k,{u:len(t)for u,t in v.items()},dependence(v),flush=True)
        if k.endswith('_9'):continue
        u=min(v,key=lambda a:len(v[a]))
        D,E,P=star(k,v[u])
        print([(str(pp(z)),int(m[0,0]))for z,m in D.items()])
        print(k,u,len(E),P[:5],check(D,E,P[0][1]),flush=True)

if __name__=='__main__':survey()

