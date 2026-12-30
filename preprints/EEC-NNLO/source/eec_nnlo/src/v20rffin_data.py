"""Terms for the open-angle full-mass RR projection, omitting the reserved cycles."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rfour import group_rows,generate,path,degree,results,save_lines,Q,Counter,defaultdict,json,gzip,lru_cache,ang
from v20jet4 import orbits4
from hashlib import sha256


def owned(I,p):
    return I in ((15,),(15,15)) and p not in ((0,3,4),(1,2,4),(0,1,2,3))


def name(N):return results/f'v20rffin_in_{N}.jsonl.gz'


def extract(N):
    data=defaultdict(list)
    stream=group_rows(N)if path(N).exists()else generate(N,groups={(15,),(15,15)})
    for I,J,P in stream:
        if I not in ((15,),(15,15)):continue
        for c,b,x,d,n,q in P:
            p=tuple(i for i,v in enumerate(d)if v<0)
            if owned(I,p):data[I,p,J].append([c,b,x,d,n,q])
    save_lines(name(N),([*k,v]for k,v in sorted(data.items())))
    return data


def source(N=1):
    if not name(N).exists():extract(N)
    with gzip.open(name(N),'rt',encoding='utf8')as stream:
        for s in stream:
            I,p,J,U=json.loads(s)
            yield (tuple(I),tuple(p),tuple(J)),U


@lru_cache(None)
def permute(perm):
    return tuple(ang.index(tuple(sorted((perm[i],perm[j]))))for i,j in ang)


def orbit(key):
    I,p,J=key
    for perm in orbits4:
        g=permute(perm)
        t=tuple(sorted(g[i]for i in p))
        m=tuple(sorted(sum(1<<perm[i]for i in range(4)if u>>i&1)for u in J))
        yield (I,t,m),perm


def db(N=1,merge=True,only=None):
    A=defaultdict(lambda:defaultdict(Q));C=defaultdict(Counter)
    for key,U in source(N):
        k,perm=min(orbit(key))if merge else(key,orbits4[0])
        if only is not None and k not in only:continue
        g=permute(perm)
        for c,b,x,d,n,q in U:
            r=tuple(x[i]for i in perm);t=tuple(d[i]for i in g)
            A[k][c,b,r,t]+=Q(n,q)
            C[k][c]+=1
    return {k:([(c,b,x,d,v)for(c,b,x,d),v in a.items()if v],C[k])for k,a in A.items()}


def info(N=1):
    A=db(N)
    print('groups',len(A),sum(sum(c.values())for v,c in A.values()),sum(len(v)for v,c in A.values()))
    for g in range(4):
        stat=Counter()
        for (I,p,J),(v,count)in A.items():
            if len(p)!=g:continue
            for c,b,x,d,m in v:
                stat['classes',p]+=1
                stat['arg',len(I)-sum(d)]+=1
                stat['positive',sum(max(0,i)for i in d)]+=1
                stat['degree',degree(I,J,x)]+=1
                stat['power',b]+=1
        print(g,stat)


if __name__=='__main__':info()
