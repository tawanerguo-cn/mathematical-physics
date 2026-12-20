"""Exact rational witnesses for the extra C-parameter moment directions."""
from v17face import *
from v17momentfan import extended
from v16group_cover import parents
def test(e,P,w,T):
    n=len(set(e))+4
    point=[2,3,5,7,11,13,17,19,23,29][:n]
    zero=(0,)*10
    lead={};low={}
    @lru_cache(None)
    def value(a):return prod(x**k for x,k in zip(point,a))
    for j,f in enumerate(P):
        for m,v in f.terms():
            m=tuple(map(int,m));k=j,m[n:-1]
            val=sum(i*h for i,h in zip(w,m[:n]))
            if k not in low or val<low[k]:low[k]=val;lead[k]=0
            if val==low[k]:lead[k]+=v*value(m[:n])
    a=[1,1,3]+[e.count(x)for x in sorted(set(e))]+[2]
    base=sum(i*j for i,j in zip(a,w))+sum(low[j,zero]*p for j,p in enumerate([-1,-3,2,-3,-1]))
    keys=sorted(k for k in lead if any(k[1]))
    @lru_cache(None)
    def parts(m,j=0):
        if not any(m):return [()]
        r=[]
        for i in range(j,len(keys)):
            p=keys[i][1]
            if all(u>=v for u,v in zip(m,p)):r.extend((keys[i],)+g for g in parts(tuple(u-v for u,v in zip(m,p)),i))
        return r
    @lru_cache(None)
    def poly(m):
        v=0
        for F in parts(m):
            r=base+sum(low[k]-low[k[0],zero]for k in F)
            assert r>=0
            if r:continue
            i=sum(j==2 for j,p in F)
            v+=Q(fall(2,0,i)[0]*fall(-3,0,len(F)-i)[0],prod(factorial(t)for t in Counter(F).values()))*prod(lead[k]/lead[k[0],zero] for k in F)
        return v*(-1)**sum(m)*prod(map(factorial,m))
    out={}
    for (c,i),N in T.items():
        if i:continue
        v=sum(t*poly(m)for m,t in N.items())
        if v:out[c]=str(v)
    return out
def job(e):
    P=extended(e,True)
    return [e,[[w,test(e,P,w,T[j][e])] for j,L in enumerate(E[e])for w,l,s in L]]
def run():
    global T,E
    E={tuple(e):(A,B)for e,n,A,B in json.load(open(root/'results/v17momentfan.json'))if A or B}
    T=[traces2({e for e,(a,b)in E.items()if a}),defaultdict(dict)]
    for c,k,e,N in parents():
        if e in E and not k:T[1][e][c,k]={tuple(map(int,m)):v for m,v in N.terms()}
    with Pool(4)as pool:out=list(pool.imap(job,sorted(E)))
    H=Counter()
    for e,A in out:
        for i,(w,v)in enumerate(A):H[i>=len(E[e][0]),w[-1],bool(v)]+=1
    print(H,flush=True)
    (root/'results/v17endpoint.json').write_text(json.dumps(dict(scope='Reduced numerator rational witness at first n primes, raw then compressed in momentfan order. Zero is not proof.',rows=out))+'\n')
if __name__=='__main__':run()
