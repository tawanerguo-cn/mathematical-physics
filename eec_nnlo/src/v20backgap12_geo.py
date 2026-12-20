"""Search positive dlog orders for graph families after reflection."""
from v20backrrone_geo import paths,unpack,ring,sub,fkey,getset
from v20backgap12_mirror import *
def simple(k):
    for fs,rows in sorted(reflected_families(k).items()):
        if len(fs)!=4:continue
        ids=sorted(set(tuple(i for i,v in enumerate(t[7:14])if i in (2,4,5,6)and v<0)for c,t,w in rows))
        cnt=Counter()
        for j in range(4):
            key=(fs[j],*fs[:j],*fs[j+1:])
            h=H(key)
            W=[unpack(h,t)for t in [h.U,h.V,*h.B]]
            for id in ids:
                sols=paths(getset([W[0],W[1]]+[W[i+2]for i in id]),tuple(range(5)))
                if sols:cnt[id,j]=min(sols)
        print(tag(fs),len(rows),ids,dict(cnt),flush=True)
def plan(v,e):
    w=((0,0,0),(1,0,0),(0,1,0))if v[0]==0 else ((0,0,0),(1,0,-1),(1,1,-1))
    h=[w[i]for i in v[1:]]
    M=[sub(j,h[0])for j in h[1:]]
    U=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
    t=[U[i]for i in e]
    return tuple((x,y,0,0,0,z)for x,y,z in M)+tuple((0,0,*sub(j,t[0]),0)for j in t[1:])
@lru_cache(3072)
def mapped(P,M):
    W=ring();X=W.gens();B=X[:5]+(1+X[1],)
    T=[(tuple(sum(v*z for v,z in zip(k[:5],col))for col in zip(*M)),w)for k,w in P]
    d=tuple(map(min,zip(*(h for h,w in T))))

    p=sum(w*prod((t**j for t,j in zip(B,sub(h,d))if j),start=W.constant(1))for h,w in T)
    return p,d
def plans():
    for b in [0,1]:
        for p in permutations(range(3)):
            for j in range(4):
                yield (b,*p),(j,*(w for w in range(4)if w!=j))
def search(k):
    start=time.monotonic()
    for fs,rows in sorted(reflected_families(k).items()):
        if len(fs)!=4:continue
        ids=sorted(set(tuple(i for i,v in enumerate(t[7:14])if i in (2,4,5,6)and v<0)for c,t,w in rows))
        h=H(fs);W=[fkey(unpack(h,t))for t in [h.U,h.V,*h.B]]
        sols=defaultdict(list)
        for p,u in plans():
            M=plan(p,u)
            z=[mapped(q,M)[0]for q in W]
            for unit in [tuple(sorted(set(chain(*ids)))),*ids]:
                S=getset([z[0],z[1],*(z[i+2]for i in unit),*([1+ring().gens()[1]]if p[0]else [])])
                order=paths(S,tuple(range(5)))
                if order:sols[unit].append((*min(order),p,u))
        print(tag(fs),len(rows),ids,{c:min(h)for c,h in sols.items()},round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
    install(850)
    (simple if len(sys.argv)>2 else search)(int(sys.argv[1]))
