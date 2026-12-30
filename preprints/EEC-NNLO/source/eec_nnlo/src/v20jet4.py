"""All b records entering the q -> 4 tree, from the actual vector-current RR traces.
Pair 01 is measured, 4 is the recoil. x0+x1+x2+x3=1. p0=0, p1^2=1.
Internal s_ij -> x_i*x_j*|p_i-p_j|^2, outer s_i4 -> x_i.
"""
from v20input import *
from itertools import product
from math import factorial
from flint import fmpq_poly as Poly
E5=list(combinations(range(5),2))
ang=list(combinations(range(4),2))[1:]
orbits4=[p+q for p in permutations((0,1)) for q in permutations((2,3))]
def mapmask(m,p):
    return sum(1<<p[i]for i in range(5)if m>>i&1)
def mapping(ext,h):
    p=list(range(5));p[4]=h;p[h]=4
    rows=[]
    for a in orbits4:
        orient=tuple((*a,4)[p[i]] for i in range(5))
        edges=[tuple(sorted((orient[i],orient[j])))for i,j in E5]
        H=tuple(sorted(mapmask(m,orient)for m in ext))
        I=tuple(m for m in H if m<16 and m.bit_count()>=3)
        J=tuple(m-16 for m in H if m>=16 and m.bit_count()>=3)
        pair=tuple(m for m in H if m.bit_count()==2)
        X=tuple(tuple(j for j,t in enumerate(edges)if i in t)for i in range(4))
        D=tuple(edges.index(t)for t in ang)
        Y=tuple(sum((z>>i)&1 for z in pair)for i in range(4))
        L=tuple(pair.count((1<<i)+(1<<j))for i,j in ang)
        cols=tuple(j for j,m in enumerate(edges)if 4 not in m)
        key=(I,J,L,Y)
        rows.append((key,X,D,cols))
    return min(rows,key=lambda t:t[0])

def build():
    stats=Counter()
    groups=defaultdict(lambda:defaultdict(Q))
    for i,(e,rows) in enumerate(getlines('RR')):
        z=[(c,b,tuple(map(int,m)),n,d)for c,b,m,n,d in rows]
        stats['trace_records']+=len(rows)
        for h in (2,3,4):
            (I,J,L,Y),X,D,cols=mapping(e,h)
            count=sum(1 for m in e if not m>>h&1)
            if count<3:continue
            active=0
            for c,b,v,n,d in z:
                j=count-sum(v[u]for u in cols)
                if j<3:continue
                assert j==3 and c<=4
                x=tuple(sum(v[u]for u in t)-y for t,y in zip(X,Y))
                l=tuple(v[t]-y for t,y in zip(D,L))
                assert sum(x)==-5+2*len(I)+len(J)
                groups[I,J][c,b,x,l]+=Q(n,d)
                active+=1
            stats['leading_records']+=active
            stats['leading_charts']+=int(active>0)
    def items():
        for (I,J),T in sorted(groups.items()):
            P=[[c,b,x,d,int(v.p),int(v.q)]for (c,b,x,d),v in sorted(T.items())if v]
            if P:
                stats['groups']+=1;stats['routes']+=len(P)
                yield [I,J,P]
    save_lines(results/'v20jet4_rows.jsonl.gz',items())
    (results/'v20jet4_info.json').write_text(json.dumps(dict(stats),indent=2)+'\n',encoding='utf8')
    print(stats,flush=True)
def series():
    with gzip.open(results/'v20jet4_rows.jsonl.gz','rt',encoding='utf8') as f:
        for s in f:yield json.loads(s)
if __name__=='__main__':build()
