from v16all import *
from v8trace import C,Q
from math import factorial,prod,comb
def traces(need):
    out=defaultdict(lambda:C.constant(0))
    for src in ('RRg','RRi','RRq','RRs'):
        raw=defaultdict(lambda:C.constant(0))
        for c,w,E,N in rrblocks(src):
            if w(0) and any(e in need for e,p in trans(tuple(E))):
                raw[c,tuple(E)]+=N*w(0)
        for (c,E),N in raw.items():
            for e,p in trans(E):
                if e in need:out[e,c]+=N.compose(*(C.gen(p.index(i))for i in range(10)))
    return {e:{c:N.to_dict()for (m,c),N in out.items()if m==e and N}for e in need}
def check(ext,d,S,T):
    P=factors(ext);B=factors(ext,False);ctx=B[0].context();n=len(set(ext))+3
    Z=ctx.constant(0);zero=(0,)*10
    out=[]
    for ids,L in S:
        V=np.array(d['rays'])[ids].sum(0)
        deg=[min(V@x for x in supp(p))for p in B]
        shift=int(V@np.array([1,1,3]+[ext.count(x)for x in sorted(set(ext))])+np.dot(deg,[-1,-3,2,-3]))
        # homogeneous source layers, relative to the unsourced minimum
        D=[]
        for j in (2,3):
            layers=defaultdict(dict)
            for e,c in P[j].terms():
                e=tuple(map(int,e))
                a=int(V@e[:n])-deg[j]
                layers[e[n:-1],a][e[:n]+e[-1:]]=c
            D.append({k:ctx.from_dict(v)for k,v in layers.items()})
        A,K=[p.pop((zero,0)) for p in D]
        @lru_cache(None)
        def power(i,j,m,r):
            if i+j==0:return ctx.constant(1)if not any(m)and r==0 else Z
            if i+j>sum(m):return Z
            a=Z
            for (w,l),p in D[int(i==0)].items():
                if any(w) and all(v<=u for v,u in zip(w,m)):
                    a=a+p*power(max(i-1,0),j-int(i==0),tuple(u-v for u,v in zip(m,w)),r-l)
            return a
        values={}
        for string in L:
            m=tuple(map(int,string))
            assert sum(m)==4
            values[m]=sum((comb(2,i)*(-1)**j*comb(j+2,2)*A**(2-i)*K**(4-j)*power(i,j,m,-shift) for i in range(3)for j in range(5-i)),Z)*prod(map(factorial,m))
        colors={c:len(sum((v*t.get(m,0)for m,v in values.items()),Z))for c,t in T.items()}
        out.append(dict(ids=ids,nonzero=sum(bool(x)for x in values.values()),colors=colors))
    return out
def run():
    D={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    S={tuple(e):v for e,_,v in json.load(open(root/'results/v16rawbound.json'))if v}
    T=traces(S);out=[]
    for e,v in S.items():
        assert all(sum(D[e]['lower'][i]for i in ids)==0 and all(D[e]['lower'][i]==0 for i in ids) for ids,L in v)
        c=check(e,D[e],v,T[e])
        print(e,len(c),sum(x['nonzero']for x in c),sum(any(x['colors'].values())for x in c),flush=True)
        out.append([e,c])
    (root/'results/v16fifth.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':run()
