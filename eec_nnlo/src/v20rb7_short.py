"""Polynomial contiguous shifts and early contraction of the two mass faces."""
from v20rb7_deep import *

def ap_reduce(h,lo,F):
    p0,n0,a0,s0,t0=lo
    D=AP([0,-1,1])
    M=[[(AP([-F.B[i,j],F.A[i,j]+F.B[i,j]]))for j in range(3)]for i in range(3)]
    @lru_cache(None)
    def red(p,n,a,s,t):
        if (p,n,a,s,t)==lo:return [AP([1]),AP([]),AP([])]
        if p>p0:prev=red(p-1,n,a,s,t);r=2*h+p
        elif n>n0:prev=red(p,n-1,a,s,t);r=C(n-1)
        elif t<t0:prev=red(p,n,a,s,t+1);r=4*h+2+t
        elif s<s0:prev=red(p,n,a,s+1,t);r=-2*h-s
        else:prev=red(p,n,a-1,s,t);r=1-h-a
        q=1/r
        out=[z+(z.derivative()*D)*q for z in prev]
        for j in range(3):
            out[j]+=sum((prev[i]*M[i][j] for i in range(3)),AP([]))*q
        return out
    def fn(*k):
        return {(j,i):v for i,p in enumerate(red(*k))for j,v in enumerate(p.coeffs())if not v.is_zero()}
    return fn

def coalesce(res,debug=False):
    zero=lambda:0*next(iter(res.values()))
    out=defaultdict(zero)
    # Exact terms that cancel in rational arithmetic may carry small ball radii.
    for (t,x,l,a,s),v in res.items():
        if all(w.contains(0)for w in v.entries()):continue
        if t[0]=='F' and t[-1]:
            _,p,n,u,d,m=t
            for j in range(m+1):
                out[('F',p-j,n,u,d,0),x-m,l,a,s]+=v*(comb(m,j)*(-1)**j)
        else:out[t,x,l,a,s]+=v
    ans={k:v for k,v in out.items()if not all(w.contains(0)for w in v.entries())}
    if debug:
        print('support',Counter(k[0][0]for k in ans),Counter(t[0]for t in set(k[0]for k in ans)),flush=True)
    return ans

def short_join(low,H,res,keys,debug=False):
    offset=min(k[1] for k in res)
    l0=min(k[2] for k in res)
    n=low.dim
    x=AP([1,-1]);L=AP([0,1])
    @lru_cache(None)
    def weight(k,l):return x**(k-offset)*L**(l-l0)
    rd=defaultdict(lambda:AP([]))
    for (t,k,l,a,s),z in res.items():
        pol=weight(k,l)
        for m,w in enumerate(z.entries()):
            if not w.contains(0):rd[t,a,s,m]+=w*pol
    @lru_cache(None)
    def edge(r):
        D={k:z.tolist()[r]for k,z in H.items()}
        return {i:AP([C(0)]+[D[j][i]for j in range(1,max(D)+1)]) for i in range(n)}|{n+r:AP([1])}
    @lru_cache(None)
    def face(t):
        rows=low.face(t);m=max(j for j,i in rows)
        return tuple(AP([rows.get((j,i),C(0))for j in range(low.j0,m+1)]) for i in range(3))
    @lru_cache(None)
    def proj(d,j):
        p=low.proj(d%2,d//2,j)
        return [[AP([v[i,l]for v in p])for l in range(n)]for i in range(3)]
    out=defaultdict(lambda:AP([]))
    bulk=defaultdict(lambda:defaultdict(dict))
    for (t,a,s,m),row in rd.items():
        if t[0]=='F':
            for i,w in enumerate(face(t)):out[a,s,m,i]+=w*row
        elif t[0]=='T':
            for j,z in edge(t[1]).items():out[a,s,m,j]+=z*row
        else:
            bulk[low.d(t)][a,s,m][t]=row
    if debug:print('bulk',[(d,len(set(t for rows in v.values()for t in rows)))for d,v in bulk.items()],flush=True)
    for d,sets in bulk.items():
        indices=sorted({t for rows in sets.values()for t in rows})
        index={t:j for j,t in enumerate(indices)}
        width=max(j-low.j0 for t in indices for j,i in low.face(t))+1
        U=Mat(len(indices),3*width)
        for r,t in enumerate(indices):
            for (j,i),w in low.face(t).items():U[r,3*(j-low.j0)+i]=w/2
        for key,rows in sets.items():
            maxdeg=max(p.degree()for p in rows.values())
            W=Mat(maxdeg+1,len(indices))
            for t,p in rows.items():
                for m,v in enumerate(p.coeffs()):W[m,index[t]]=v
            for c,row in enumerate((W*U).transpose().tolist()):
                p=AP(row)
                j,i=divmod(c,3)
                for l,v in enumerate(proj(d,j)[i]):
                    if v:out[(*key,l)]+=p*v
    G=defaultdict(dict)
    for (a,s,m,j),z in out.items():
        for k,w in enumerate(z.coeffs()):
            G[k+l0,0,a,s,0][keys[m],j]=w.mid()
    return G,offset

def short(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    st=time.monotonic()
    def show(*v):
        if debug:print(*v,round(time.monotonic()-st,2),flush=True)
    keys,res,pol=descend(h,tab)
    seed=canonical(h,pol,res)
    show('canonical',seed,len(res))
    res=coalesce(compress(h,res),debug)
    show('compressed',len(res))
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    low=Lower(h,N,specs,ap_reduce)
    F,H=transport(h,N,low,seed)
    show('connection',low.lo,low.j0,low.levels,len(specs))
    F=Sys(F.A.mid(),F.B.mid(),F.v.mid())
    G,offset=short_join(low,H,res,keys,debug)
    show('weights',offset,len(G))
    low.clear()
    return outer_fast(F.wt(0,2*h+1),G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=int(sys.argv[2])if len(sys.argv)>2 else 625
    h=C('1.043').mid()
    T=inputs((int(sys.argv[1]),))
    tab=compile2(T)
    st=time.monotonic()
    ans=short(h,tab,184,('0.5','M1'),'1e-13','1e-14',True)
    print('elapsed',time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),h-1,146)
    for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)

