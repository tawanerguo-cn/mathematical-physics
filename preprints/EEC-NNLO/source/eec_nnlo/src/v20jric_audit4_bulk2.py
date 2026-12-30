"""Third pole at fixed shape. Keep D,E symbolic in quotient Beta integrals."""
from v20jric_audit4_bulk import *
from v20jric_audit4_quot import beta,omit
from math import prod
@lru_cache(None)
def reduce2(a,L):
    g=Q(1);t=list(a);M=Counter()
    for P,n in L:
        if not n:continue
        h=tuple(map(min,zip(*(e for e,x in P))))
        P=tuple(sorted((tuple(i-j for i,j in zip(e,h)),x)for e,x in P))
        t=[q+n*v for q,v in zip(t,h)]
        if len(P)==1:g*=P[0][1]**n
        else:M[P]+=n
    if len(a)==2:
        r=D**int(t[0])*E**int(t[1])*sy.Rational(str(g))
        for p,n in M.items():
            r*=sum(D**int(i)*E**int(j)*sy.Rational(str(w))for (i,j),w in p)**int(n)
        return r
    for i,u in enumerate(t[:-2]):
        active=[(P,n)for P,n in M.items()if n and any(e[i]for e,x in P)]
        if len(active)!=1:continue
        p,n=active[0]
        if max(e[i] for e,x in p)!=1:continue
        out=[]
        for poly,v in M.items():
            if not v:continue
            if poly==p:
                for j,m in enumerate((v+u,-u)):
                    out.append((tuple((omit(e,i),x)for e,x in p if e[i]==j),m))
            else:out.append((tuple((omit(e,i),x)for e,x in poly),v))
        return sy.Rational(str(g*beta(u,-n-u)))*reduce2(tuple(omit(t,i)),tuple(out))
    raise ValueError((a,L))
def pieces2(T,N):
    lo,wl,V,U,y,slope,ar,weights=prepare(T,N)
    for b,k,A,H,w in weights:
        J=H<=0
        seen=set()
        for q in y:
            n=J[:,q].sum(1)+1-b
            tmp=defaultdict(list)
            for i in np.flatnonzero(n>=3):
                f=q[H[i,q]<=0]
                assert n[i]==3 and not any(H[i,f]) and all(slope[f]!=0)
                key=i,tuple(sorted(f))
                if key in seen:continue
                seen.add(key)
                tmp[tuple(map(int,f))].append(i)
            for f,idx in tmp.items():
                f=list(f);z=[j for j in q if j not in f]
                pre=Q(8*abs(int(fmpz_mat(U[q].tolist()).det())),prod(map(int,slope[f])))
                L=[]
                for (G,R,cf),a in zip(ar,wl):
                    if not a:continue
                    g=defaultdict(Q)
                    for t in np.flatnonzero((R[:,f]==0).all(1)):
                        g[tuple(map(int,R[t,z]))+(int(G[t,2]),int(G[t,-1]))]+=cf[t]
                    L.append((tuple(g.items()),int(a)))
                for i in idx:
                    exp=tuple(map(int,H[i,z]))+(int(A[i,2]+lo[2]-1),int(A[i,-1]+lo[-1]))
                    yield k,sy.Rational(str(pre*w[i]))*reduce2(exp,tuple(L))
def evaluate(T,N):
    a=[0,0,0]
    for k,p in pieces2(T,N):a[2-k]+=p
    a=[sy.factor(t)for t in a]
    print(N,a,sy.factor(sum(a)),flush=True)
    return a
def compute2(c):
    data={}
    for N,T in rows(c).items():
        data[''.join(map(str,N))]=evaluate(T,N)
    total=[sy.factor(sum(g))for g in zip(*data.values())]
    result=dict(by_N_detector=data,detector_order=['12','02','01'],sum_by_detector=total,sum=sy.factor(sum(total)))
    print(c,result['sum_by_detector'],result['sum'])
    (results/f'v20jric_audit4_bulk2_{c}.json').write_text(json.dumps(result,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    for c in sys.argv[1:]:compute2(c)
