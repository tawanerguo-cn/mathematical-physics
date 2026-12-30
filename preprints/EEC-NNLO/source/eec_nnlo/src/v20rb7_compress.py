"""Use R and S integrations by parts to eliminate numerator powers before angular shifts."""
from v20rb7_transport import *

def compress(h,res):
    eta=2*h+1
    zero=lambda:0*next(iter(res.values()))
    out=defaultdict(zero)
    bk=lambda:defaultdict(lambda:defaultdict(zero))
    powers=bk();arr=bk();ws=bk()
    for (t,k,l,a,s),z in res.items():
        if t[0]!='B':
            out[t,k,l,a,s]+=z
            continue
        _,p,v,u,d,m,n=t
        powers[m+n][(p,v,u,d,m,n),k,l,a,s]+=z
    for w in range(max(powers),-1,-1):
        for ((p,v,u,d,m,n),k,l,a,s),z in powers.pop(w).items():
            if n>m:m,n,u,d=n,m,d,u
            if n:
                # RS=(1-K)/x.
                powers[w-2][(p,v,u,d,m-1,n-1),k-1,l,a,s]+=z
                powers[w-2][(p-1,v,u,d,m-1,n-1),k-1,l,a,s]-=z
            elif m:
                # Integrate d/dS at fixed R, w.
                z=z/(eta+p-1)
                out[('F',p-1,v,u,d,m-1),k-1,l,a,s]+=z
                powers[w-1][(p-1,v-1,u,d+1,m-1,0),k-1,l,a,s]-=z*(4*h+v)
            else:
                arr[v][(p,u,d),k,l,a,s]+=z
    for v,parts in arr.items():
        for ((p,u,d),k,l,a,s),z in parts.items():
            if u<d:u,d=d,u
            out[('B',p,v,u,d,0,0),k,l,a,s]+=z
    return out

def join_weights(low,H,res,keys):
    from flint import acb_poly as AP
    offset=min(k[1] for k in res)
    l0=min(k[2] for k in res)
    n=low.dim
    d=n+2
    @lru_cache(None)
    def kern(t):
        if t[0]=='T':
            r=t[1]
            D={k:z.tolist()[r]for k,z in H.items()}
            return {i:AP([C(i==n+r)]+[D[j][i]for j in range(1,max(D)+1)]) for i in range(n)}|{n+r:AP([1])}
        D={k:z.tolist()[0]for k,z in low.coefficient(t).items()}
        return {i:AP([D.get(j,[0]*n)[i]for j in range(max(D)+1)])for i in range(3 if t[0]=='F'else n)}
    x=AP([1,-1]);L=AP([0,1])
    @lru_cache(None)
    def weight(k,l):return x**(k-offset)*L**(l-l0)
    rd=defaultdict(lambda:AP([]))
    for (t,k,l,a,s),z in res.items():
        pol=weight(k,l)
        for m,w in enumerate(z.entries()):
            if not w.is_zero():rd[t,a,s,m]+=w*pol
    out=defaultdict(lambda:AP([]))
    for (t,a,s,m),row in rd.items():
        for j,z in kern(t).items():out[a,s,m,j]+=z*row
    G=defaultdict(dict)
    for (a,s,m,j),z in out.items():
        for k,w in enumerate(z.coeffs()):
            G[k+l0,0,a,s,0][keys[m],j]=w.mid()
    return G,offset

def fastedge(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    st=time.monotonic()
    keys,res,pol=descend(h,tab)
    seed=canonical(h,pol,res)
    if debug:print('canonical',seed,len(res),time.monotonic()-st,flush=True)
    res=compress(h,res)
    if debug:print('compressed',len(res),time.monotonic()-st,flush=True)
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    low=Lower(h,N,specs)
    F,H=transport(h,N,low,seed)
    if debug:print('connection',low.lo,low.j0,low.levels,len(specs),time.monotonic()-st,flush=True)
    G,offset=join_weights(low,H,res,keys)
    if debug:print('weights',offset,len(G),time.monotonic()-st,flush=True)
    low.clear()
    return outer_fast(F.wt(0,2*h+1),G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=870
    h=C('1.043').mid()
    T=inputs(tuple(map(int,sys.argv[1:]))or (357,))
    tab=compile2(T)
    st=time.monotonic()
    ans=fastedge(h,tab,225,('0.5','M1'),'1e-13','1e-14',True)
    print('elapsed',time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),h-1,146)
    for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)
