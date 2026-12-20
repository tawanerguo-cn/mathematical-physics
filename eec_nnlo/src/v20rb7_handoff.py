"""Shift radial weights collectively, keeping the external variable in monomials."""
from v20rb7_short import *
from v20rb7_more import build

def pack(low,H,res,keys,debug=False,grouped=False):
    start=time.monotonic()
    def show(*v):
        if debug:print(*v,round(time.monotonic()-start,2),flush=True)
    offset=min(k[1] for k in res)
    l0=min(k[2] for k in res)
    n=low.dim
    x=AP([0,1]);L=AP([1,-1])
    @lru_cache(None)
    def weight(k,l):return x**(k-offset)*L**(l-l0)
    @lru_cache(None)
    def edge(r):
        D={k:z.tolist()[r]for k,z in H.items()}
        return {i:AP([C(0)]+[D[j][i]for j in range(1,max(D)+1)]) for i in range(len(next(iter(D.values()))))}|{n+r:AP([1])}
    @lru_cache(None)
    def face(t):
        rows=low.face(t);m=max(j for j,i in rows)
        return tuple(AP([rows.get((j,i),C(0))for j in range(low.j0,m+1)]) for i in range(3))
    direct=defaultdict(list)
    field=defaultdict(lambda:AP([]))
    topweights=defaultdict(lambda:AP([]))
    bulk=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:AP([]))))
    for (t,k,l,a,s),vec in res.items():
        if t[0]=='B':
            d=low.d(t)
            w=weight(k,l)
            for m,v in enumerate(vec.entries()):
                if not v.contains(0):bulk[d][a,s,m][t]+=w*v
        else:
            if t[0]=='T':
                for m,v in enumerate(vec.entries()):
                    if not v.contains(0):topweights[t[1],a,s,m]+=weight(k,l)*v
                continue
            if grouped:
                direct[t,a,s].append((k,l,vec))
                continue
            cols=enumerate(face(t))
            vals=vec.entries()
            for i,z in cols:
                for m,v in enumerate(vals):
                    if not v.contains(0):field[k,l,a,s,m,i]+=z*v
    @lru_cache(None)
    def mon(k,l):return L**k*x**l
    if grouped:
        show('packed',len(direct))
        for (t,a,s),rows in direct.items():
            k0=min(k for k,l,w in rows);l1=min(l for k,l,w in rows)
            pol=[AP([])for _ in keys]
            for k,l,vec in rows:
                f=mon(k-k0,l-l1)
                for m,w in enumerate(vec.entries()):
                    if not w.contains(0):pol[m]+=f*w
            for i,z in enumerate(face(t)):
                for m,v in enumerate(pol):
                    if v:field[k0,l1,a,s,m,i]+=z*v
        direct.clear()
    out=defaultdict(lambda:AP([]))
    for (r,a,s,m),p in topweights.items():
        for i,w in edge(r).items():
            out[a,s,m,i]+=p(L)*w
    for (k,l,a,s,m,i),p in field.items():
        out[a,s,m,i]+=p*mon(k-offset,l-l0)
    show('direct',len(field))
    # Convert powers (1-xt)^j in the radial integral to (xt)^r, then
    # advance simultaneous moments using the two-term matrix recurrence.
    bank=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:[AP([])for _ in range(3)])))
    for d,sets in bulk.items():
        indices=sorted({t for rows in sets.values()for t in rows})
        index={t:j for j,t in enumerate(indices)}
        width=max(p.degree()for t in indices for p in face(t))+1
        U=Mat(len(indices),3*width)
        for r,t in enumerate(indices):
            for i,p in enumerate(face(t)):
                for j,w in enumerate(p(L).coeffs()):U[r,3*j+i]=w/2
        for key,rows in sets.items():
            maxdeg=max(p.degree()for p in rows.values())
            W=Mat(maxdeg+1,len(indices))
            for t,p in rows.items():
                r=index[t]
                for m,v in enumerate(p.coeffs()):W[m,r]=v
            for c,row in enumerate((W*U).transpose().tolist()):
                j,i=divmod(c,3)
                bank[d%2][d//2+j][key][i]+=AP(row)*x**j
    show('matrix')
    dest=defaultdict(lambda:AP([]))
    for pi,ds in bank.items():
        F=low.base;I=eye(3)
        top=low.levels[pi]
        for k in range(min(ds),top):
            a=2*low.h+C(pi)/2+k
            X=(F.A+a*I).inv().tolist()
            R=((F.A+a*I).inv()*(F.A+F.B+(a+1)*I)).tolist()
            for key,col in ds.pop(k).items():
                nxt=ds[k+1][key]
                for i in range(3):
                    dest[(*key,i)]+=sum((col[j]*X[j][i]for j in range(3)),AP([]))*L
                    nxt[i]+=sum((col[j]*R[j][i]for j in range(3)),AP([]))*x
        for key,col in ds[top].items():
            for i,p in enumerate(col):dest[(*key,low.mats[pi]+i)]+=p
    for key,p in dest.items():out[key]+=p(L)
    show('recurrence')
    G=defaultdict(dict)
    for (a,s,m,j),z in out.items():
        for k,w in enumerate(z.coeffs()):
            G[k+l0,0,a,s,0][keys[m],j]=w.mid()
    return G,offset

def handoff(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    st=time.monotonic()
    def show(*v):
        if debug:print(*v,round(time.monotonic()-st,2),flush=True)
    high=ctx.prec
    ctx.prec=345 if N<190 else 445
    keys,res,pol=descend(h,tab)
    seed=canonical(h,pol,res)
    res=coalesce(compress(h,res),debug)
    show('reduced',seed,len(res))
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    ctx.prec=high
    low=Lower(h,N,specs,ap_reduce)
    F,H=transport(h,N,low,seed)
    show('connection',low.lo,low.j0,low.levels,len(specs))
    F=Sys(F.A.mid(),F.B.mid(),F.v.mid())
    ctx.prec=345 if N<190 else 445
    G,offset=pack(low,H,res,keys,debug)
    ctx.prec=high
    show('weights',offset,len(G))
    low.clear()
    return outer_fast(F.wt(0,2*h+1),G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=825
    h=C('1.043').mid()
    T=inputs((39,))
    tab=compile2(T)
    if 'probe' in sys.argv:
        st=time.monotonic()
        ans=handoff(h,tab,184,('0.5','M1'),'1e-13','1e-14',True)
        print('elapsed',time.monotonic()-st,flush=True)
        ref=evaluate(collect(T),h-1,146)
        for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)
    else:
        build('39',T,tab,handoff,sys.argv[1:],settings=((8,'.0035',171),(10,'.0018',201)),
              check=((184,'1e-11','1e-12'),(221,'1e-15','1e-16')),precision=825)




