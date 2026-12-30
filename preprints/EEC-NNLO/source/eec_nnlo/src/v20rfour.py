"""All angular powers on the RR four-particle collinear faces.
The univariate index j counts propagator powers minus numerator powers.
"""
from v20jet4 import mapping,series,E5,ang
from v20input import Q,Poly,Ctx,Counter,defaultdict,getlines,save_lines,results,ROOT,json,gzip,lru_cache,prod
from v20rfour_fan import rays3
from itertools import chain
from math import factorial
def active():
    out=defaultdict(list)
    for i,e,l,rs,v in rays3():
        y=rs+(0,)
        h=y.index(min(y))+2
        assert h not in out[i]
        out[i].append(h)
    return out

def primary(ids=None):
    charts=active()
    for i,(e,rows)in enumerate(getlines('RR')):
        if i not in charts or (ids is not None and i not in ids):continue
        z=[(c,b,tuple(map(int,m)),n,d)for c,b,m,n,d in rows]
        for h in charts[i]:
            (I,J,L,Y),X,D,cols=mapping(e,h)
            count=sum(not(m>>h&1)for m in e)
            def step():
                for c,b,v,n,d in z:
                    j=count-sum(v[u]for u in cols)
                    x=tuple(sum(v[u]for u in t)-y for t,y in zip(X,Y))
                    l=tuple(v[t]-y for t,y in zip(D,L))
                    assert sum(x)==-2-j+2*len(I)+len(J) and j<=3
                    yield j,c,b,x,l,Q(n,d)
            yield i,h,I,J,step()

def build():
    T=defaultdict(lambda:defaultdict(Q))
    counts=Counter();channels=Counter();charts=Counter()
    for i,h,I,J,rows in primary():
        seen=[]
        for j,c,b,X,D,a in rows:
            counts[j]+=1
            channels[c]+=1
            seen.append(j)
            T[j,I,J][c,b,X,D]+=a
        charts[max(seen)]+=1
    def items():
        for (j,I,J),U in sorted(T.items(),key=lambda t:(-t[0][0],*t[0][1:])):
            z=[[c,b,x,d,int(v.p),int(v.q)]for (c,b,x,d),v in sorted(U.items())if v]
            if z:yield [j,I,J,z]
    save_lines(results/'v20rfour_rows.jsonl.gz',items())
    d=dict(records=counts,colors=channels,charts=charts,groups=len(T))
    print(d,flush=True)
    (results/'v20rfour_info.json').write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')

def base_rows(jmin=-100):
    with gzip.open(results/'v20rfour_rows.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            j,I,J,z=json.loads(line)
            if j<jmin:break
            yield j,tuple(I),tuple(J),z
if __name__=='__main__':build()

# The reference recoil is 4. All coordinates in ang are labelled 02 03 12 13 23.
# A power z^(N-1+3b) is wanted. Reg means the exponent of (s0123)^(-reg).
ctx4=Ctx.get(('x','y','r','s','e','u','z','v','w','b','reg'))
X4=ctx4.gens()[:4]
a4=ctx4.gens()[4:9];b,reg=ctx4.gens()[-2:]
zero4=ctx4.constant(0)
one4=ctx4.constant(1)
def edge(i,j):
    s=tuple(sorted((i,j)))
    return one4 if s==(0,1)else a4[ang.index(s)]
@lru_cache(None)
def mass(I):
    return sum((X4[i]*X4[j]*edge(i,j)for i in range(4)for j in range(i+1,4)
                if I>>i&1 and I>>j&1),zero4)
B4=[sum(X4[j]*edge(i,j)for j in range(4)if j!=i)for i in (0,1)]
def choose(v,n):
    w=one4
    for j in range(n):w=w*(v-j)/(j+1)
    return w

@lru_cache(None)
def shifts(N,n,J,analytic=False):
    """(new J, polynomial) after inverse angular series. Keeps masses I in the denominator."""
    ell=N+3*b-(reg if analytic else 0)
    P=[(B4[0],ell+1,None),(B4[1],ell+1,None),
       (mass(15),-ell-5-5*b+(reg if analytic else 0),None)]
    P.extend((mass(k),-m,k) for k,m in Counter(J).items())
    T={(0,J):one4}
    for H,a,k in P:
        L=[choose(a,j)*H**j for j in range(n+1)]
        U=defaultdict(lambda:zero4)
        for (i,m),w in T.items():
            for j,p in enumerate(L[:n+1-i]):
                t=tuple(sorted(m+(k,)*j)) if k else m
                U[i+j,t]+=p*w
        T=U
    return tuple((u,p)for (j,u),p in T.items() if j==n and p)

def degree(I,J,X):
    """Compensating exponent of sum(x_i) in addition to -5-8b."""
    return -sum(X)-5+2*len(I)+len(J)

def newton_data(P):
    """Allow negative powers of the first nine variables via a fixed monomial multiplier."""
    out=defaultdict(dict)
    for c,j,X,D,n,d in P:
        k=(*(v+6 for v in X+D),j,0)
        assert min(k)>=0 and k not in out[c]
        out[c][k]=Q(n,d)
    return {c:ctx4.from_dict(v) for c,v in out.items()}

def rvalues(Z,analytic=False):
    for c,U in sorted(Z.items()):
        for a,v in U.terms():
            X=tuple(int(t)-6 for t in a[:4]);D=tuple(int(t)-6 for t in a[4:9])
            w=[c,int(a[9]),X,D,int(v.p),int(v.q)]
            if analytic:w.append(int(a[10]))
            else:assert not a[10]
            yield w

def generate(N,analytic=False,groups=None,cols=None):
    """Yield I, updated J and jet4 format rows, optionally with powers of reg appended."""
    assert N>=0
    from itertools import groupby
    # Input has a small number of mass groups. Preserve the largest shapes in their own batches.
    L=defaultdict(list)
    for j,I,J,P in base_rows(3-N):
        if groups is not None and I not in groups:continue
        if cols is not None:P=[t for t in P if t[0]in cols]
        if P:L[I].append((N+j-3,J,newton_data(P)))
    for I in sorted(L):
        out=defaultdict(lambda:defaultdict(lambda:zero4))
        for n,J,W in L.pop(I):
            for K,Z in shifts(N,n,J,analytic):
                for c,P in W.items():out[K][c]+=P*Z
        for K in sorted(out):
            P=list(rvalues(out.pop(K),analytic))
            if P:yield I,K,P
def path(N,analytic=False):
    return results/('v20rfour_'+('reg_'if analytic else '')+str(N)+'.jsonl.gz')
def store(N,analytic=False):
    G={};count=Counter()
    def rows():
        for I,J,P in generate(N,analytic):
            for c,b,X,D,*_ in P:
                val=-degree(I,J,X)
                assert N<=val<=2*N
                count[c]+=1
            G[I,J]=len(P)
            yield I,J,P
    save_lines(path(N,analytic),rows())
    print(N,analytic,len(G),sum(count.values()),count,flush=True)
def group_rows(N=1,analytic=False):
    with gzip.open(path(N,analytic),'rt',encoding='utf8')as f:
        for line in f:
            I,J,P=json.loads(line)
            yield tuple(I),tuple(J),P
