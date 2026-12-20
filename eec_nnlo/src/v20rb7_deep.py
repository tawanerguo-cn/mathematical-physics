"""Accumulate common radial moment columns before polynomial contraction."""
from v20rb7_compress import *
from flint import acb_poly as AP

def fast_join(low,H,res,keys):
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
            if not w.is_zero():rd[t,a,s,m]+=w*pol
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
    bulk=defaultdict(lambda:AP([]))
    for (t,a,s,m),row in rd.items():
        if t[0]=='F':
            for i,w in enumerate(face(t)):out[a,s,m,i]+=w*row
        elif t[0]=='T':
            for j,z in edge(t[1]).items():out[a,s,m,j]+=z*row
        else:
            d=low.d(t)
            for (j,i),w in low.face(t).items():
                bulk[d,j-low.j0,i,a,s,m]+=row*(w/2)
    for (d,j,i,a,s,m),row in bulk.items():
        for l,v in enumerate(proj(d,j)[i]):
            if v:out[a,s,m,l]+=row*v
    G=defaultdict(dict)
    for (a,s,m,j),z in out.items():
        for k,w in enumerate(z.coeffs()):
            G[k+l0,0,a,s,0][keys[m],j]=w.mid()
    return G,offset

def deep(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    st=time.monotonic()
    def show(*v):
        if debug:print(*v,round(time.monotonic()-st,2),flush=True)
    keys,res,pol=descend(h,tab)
    show('descend',len(res),len(pol))
    seed=canonical(h,pol,res)
    show('canonical',seed,len(res))
    res=compress(h,res)
    show('compressed',len(res))
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    low=Lower(h,N,specs)
    F,H=transport(h,N,low,seed)
    show('connection',low.lo,low.j0,low.levels,len(specs))
    F=Sys(F.A.mid(),F.B.mid(),F.v.mid())
    G,offset=fast_join(low,H,res,keys)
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
    ans=deep(h,tab,184,('0.5','M1'),'1e-13','1e-14',True)
    print('elapsed',time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),h-1,146)
    for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)

