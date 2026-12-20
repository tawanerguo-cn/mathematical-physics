"""A0, A1, A2 eikonal denominators after integrating small loop parameters."""
from v20rvjet_region import edges,Q,results,json,gzip,Counter,prod,defaultdict,Ctx,save_lines,time,factorial
from flint import fmpq_poly as Poly
def rows():
    with gzip.open(results/'v20rvjet_region.jsonl.gz','rt',encoding='utf-8')as f:
        for line in f:
            c,E,N,d,P=json.loads(line)
            assert d==0
            yield c,tuple(E),tuple(N),P

def lower(E,N,P):
    m=len(N)
    n=sum(i<8 for i in N)
    ctx=Ctx.get(tuple('q%d'%i for i in range(7+m)))
    s=ctx.gens()[:6];a=ctx.gens()[6:-1];D=ctx.gens()[-1]
    zero=ctx.constant(0)
    # Each small shift in a soft component of the loop costs z, except when paired with the hard leg.
    L=[sum((x for x,j in zip(a[:n],N[:n]) if j>>i&1),zero)for i in range(3)]+[sum(a[n:],zero)]
    U=sum(x*L[i]*L[j]for x,(i,j)in zip(s,edges))
    V=[-sum(x*L[i+j-l]for x,(i,j)in zip(s,edges)if l in (i,j))for l in range(4)]
    tmp=defaultdict(dict)
    for t,v in P:
        tmp[tuple(t[6:11])][(*t[:6],*(0,)*m,t[11])]=Q(v)
    tab={e:ctx.from_dict(t)for e,t in tmp.items()}
    j=0
    while tab:
        nxt=defaultdict(lambda:zero)
        value=zero
        for G,X in tab.items():
            if not X:continue
            u,*b=G
            value+=X*U**u*prod(q**w for q,w in zip(V,b)if w)
            if u:nxt[(u-1,*b)]+=X*u*(u-1+D/2+sum(b))/(j+1)
            for (i,k),z in zip(edges,s):
                if b[i]*b[k]:
                    B=b.copy();B[i]-=1;B[k]-=1
                    nxt[(u,*B)]+=X*z*b[i]*b[k]/(j+1)
        for e,w in value.terms():
            f=tuple(map(int,e))
            p,q,x,r,y,t=f[:6]
            nu=f[6:-1];d=f[-1]
            eta=nu[n:]
            A=n-2-j-sum(eta)
            k=E.count(7)
            core=(p-E.count(3),q-E.count(5),r-E.count(6))
            powers=(x-E.count(9),y-E.count(10),t-E.count(12))
            ends=(E.count(14),E.count(13),E.count(11))
            assert sum(core)-k-A==-2
            assert sum(powers)-sum(ends)-sum(eta)-len(eta)==1
            yield (core,k,powers,ends,A,nu[:n],eta),d,w*prod(factorial(i)for i in eta)
        tab=nxt;j+=1

def generate():
    t=time.time()
    stats=Counter()
    result=defaultdict(Poly)
    for i,(c,E,N,P) in enumerate(rows()):
        for u,d,w in lower(E,N,P):
            result[c,N,u]+=Poly([0]*d+[w])
        if i%100==0:print(i,len(result),time.time()-t,flush=True)
    def data():
        for (c,N,key),p in sorted(result.items()):
            if p:
                stats[c,N]+=1
                yield [c,N,key,[str(w)for w in p.coeffs()]]
    save_lines(results/'v20rvjet_scalar.jsonl.gz',data())
    print(sum(stats.values()),time.time()-t,flush=True)
    print(stats,flush=True)
def get(colors=None):
    with gzip.open(results/'v20rvjet_scalar.jsonl.gz','rt',encoding='utf-8')as f:
        for line in f:
            c,N,key,p=json.loads(line)
            if colors and c not in colors:continue
            yield c,tuple(N),tuple(tuple(z) if isinstance(z,list)else z for z in key),Poly([Q(w)for w in p])
if __name__=='__main__':generate()

