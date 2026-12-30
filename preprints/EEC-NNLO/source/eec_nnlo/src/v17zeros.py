"""Symbolic check of seven zero endpoint samples, retaining all b powers."""
from v17endpoint import *
def symbolic(e,w,T):
    P=extended(e,True);n=len(w)
    X=ctx.get(tuple('u'+str(i)for i in range(n))+('b',));b=X.gen(n)
    low={};A={};zero=(0,)*10
    for j,f in enumerate(P):
        for m,c in f.terms():
            m=tuple(map(int,m));k=j,m[n:-1]
            l=sum(i*h for i,h in zip(w,m[:n]))
            if k not in low or l<low[k]:low[k]=l;A[k]={}
            if l==low[k]:A[k][m[:n]+(0,)]=c
    H={k:X.from_dict(v) for k,v in A.items()}
    keys=sorted(k for k in H if any(k[1]))
    a=[1,1,3]+[e.count(x)for x in sorted(set(e))]+[2]
    base=sum(i*j for i,j in zip(a,w))+sum(low[j,zero]*p for j,p in enumerate([-1,-3,2,-3,-1]))
    @lru_cache(None)
    def parts(m,j=0):
        if not any(m):return [()]
        r=[]
        for i in range(j,len(keys)):
            p=keys[i][1]
            if all(u>=v for u,v in zip(m,p)):r.extend((keys[i],)+g for g in parts(tuple(u-v for u,v in zip(m,p)),i))
        return r
    out=[]
    for L in T:
        F=defaultdict(lambda:X.constant(0));num=Counter()
        for (c,u),N in L.items():
            for m,t in N.items():
                for G in parts(m):
                    r=base+sum(low[k]-low[k[0],zero]for k in G)
                    assert r>=0
                    if r:continue
                    i=sum(j==2 for j,p in G);j=len(G)-i
                    v=Q((-1)**sum(m)*prod(map(factorial,m)),prod(factorial(t)for t in Counter(G).values()))
                    F[c,i,j]+=v*t*b**u*prod(H[k]for k in G)
                    num[c]+=1
        ans={}
        for c in num:
            non=[(i,j)for (d,i,j),p in F.items()if c==d and p]
            U=X.constant(0)
            if non:
                x,y=map(max,zip(*non))
                for i,j in non:
                    U+=F[c,i,j]*prod(2+b-u for u in range(i))*prod(-3-2*b-u for u in range(j))*H[2,zero]**(x-i)*H[3,zero]**(y-j)
            ans[c]=[num[c],len(U),min((int(m[-1])for m,t in U.terms()),default=None)]
        out.append(ans)
    return out
def run():
    rows=json.load(open(root/'results/v17endpoint.json'))['rows']
    E={tuple(e):w for e,L in rows for w,v in L if not v}
    T=traces2(E,full=True);B=defaultdict(dict)
    for c,k,e,N in parents():
        if e in E:B[e][c,k]={tuple(map(int,m)):v*(-1)**k for m,v in N.terms()}
    out=[]
    for e,w in E.items():
        v=symbolic(e,w,[T[e],B[e]])
        print(e,v,flush=True);out.append([e,w,v])
    (root/'results/v17zeros.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':run()
