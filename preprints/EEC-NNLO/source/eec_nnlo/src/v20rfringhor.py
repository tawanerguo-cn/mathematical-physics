from v20rfringnat import *
from v20r01pent_horner import compress as horner
def exact(D,E,order,face=None,show=True,limit=3200000,upto=4):
    ctx.cap=15
    d=len(order)+int(face is not None);N=d+1;cap=N+1
    Z=mzv(N);C=Z.base
    if face is None:A=vectors(E,N)
    else:
        C=join(Z.base,zero(1,Z.r))
        A={k:Mat([[p[i]if j==face else 0 for j in range(2)]for i in range(N+1)])for k,p in E.items()}
    signed=False
    st=monotonic()
    for i,j in enumerate(order):
        if not A:return {}
        z=len(order)-i
        if z in (3,4,5) and len(A)>150:
            A=horner(A,D,order[i:],show)
            if not A:return {}
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,mem(),round(monotonic()-st,2),flush=True)
        if i+1==len(order)and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        if z>5 and len(A)>100:
            try:A=native(A,L,N,1,show,limit,0)
            except OverflowError:A=strong(A,L,cap,1,show,5)
        else:A=strong(A,L,cap,1,show,5)
    if not signed:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
    h=sum(A.values(),zero(cap,L.dim if signed else C.nrows()))
    if not h:return {}
    V=finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
    return {str(j):str(q)for j,q in normalise(V,d).items()if q}

def rerun(idx,c):
    raw=json.loads(fname(idx,c).read_text(encoding='utf8'))
    for I,g,sec,w in chosen(idx,c):
        k=str((g,sec));v=raw['phases'][k]
        S,D,E=summed(I,g,sec,w,True)
        y=exact(D,E,tuple(v['order']))
        assert total([y,{l:'-('+x+')'for l,x in v['raw'].items()}])=={}
        print('match',idx,c,k,flush=True)
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
    if sys.argv[1]=='test':rerun(int(sys.argv[2]),int(sys.argv[3]))
    else:main(sys.argv[1:],engine=exact)
