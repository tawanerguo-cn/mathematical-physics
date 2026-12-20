"""J=5 chart. R=r/q, two orderings of alpha and beta, final letter -2."""
from v20jetF13_direct import *
from v20last import close

def prepare5(i,tri,T):
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    L=a if i==2 else a+d if i else a
    M=a*d if i==2 else d if i else a+d
    A=1+L;B=1+M;X=1+x
    K=(1+s)*X+r*x
    factors=[[(x,1)],[(r,1),(x,1),(X,-1)],[(s,1)],[(u,1)],
             [(L,1)],[(M,1)],[(X,1)],[(A,1)],[(B,1)],[(K,1),(X,-1)],
             [(1+s*A*B,1)],[(K*B+u*M,1)],[(1+u,1)],[(x,1),(r*A+L,1)]]
    order=[4,0,2,7,3,8]if i else [4,0,2,8,3,7]
    if i==2:order=[4,0,2,3,7,8]
    H={fkey(ring().gens()[k]):zero(1)for k in order}
    lookup={fkey(f):F for f,F in zip(tri.F,factors)}
    for g,m in tri.D.items():
        for f,h in lookup[g]:add(H,f,m,h)
    S=Set(H)
    seq=[S.product(lookup[z])for z in tri.K.keys]
    assert all(c==1 for c,g in seq)
    pre=S.product([(x,1),(X,-1),(a,int(i==2))])[1]
    V=defaultdict(Rat)
    for key,c in T.items():
        v=list(pre)
        for n,(_,a) in zip(key,seq):
            if n:
                for k,l in enumerate(a):
                    if l:v[k]+=l*n
        V[tuple(v)]+=c
    return H,{k:v for k,v in V.items()if v},order

def compute(i,col,limit=1650000,show=True,start=0,stop=6):
    from v20jetF13_cache import read,write
    ck=f'v20jetF13f_{col}_'
    R=Triangle((13,15),(5,))
    H,T,order=prepare5(i,R,R.expression(col))
    A=vectors(T,8);Z=mzv(6);C=Z.base
    since=time.monotonic()
    for k,x in enumerate(order):
        if k==start and k:A=read(ck+str(k))
        if k==stop:return None
        if x==0 and k>=start:A=project(A,H)
        if k in (3,4):
            a,d=ring().gens()[7:9]
            f=fkey(a*d+d+1 if k==3 else d+1)
            if f not in H:
                keys=Set(H)
                H[f]=zero(C.nrows())
                i0=Set(H).lookup[f]
                if k>=start:A={t[:i0]+(0,)+t[i0:]:v for t,v in A.items()}
        L=Stage(H,tuple(order[k:]))
        ix=Set(H).lookup.get(L.x0)
        drop=ix is None or all(t[ix]>=0 for t in A)if k>=start else k<2
        if show:print('stage',x,L.n,L.s,L.r0,L.r1,len(A),drop,round(time.monotonic()-since,1),flush=True)
        if k==5:break
        if k==3 and show and k>=start:
            for l,f in enumerate(Set(H).keys):
                print(l,str(pp(f)),min(v[l]for v in A),max(v[l]for v in A),flush=True)
        if k==4:
            H=L.connection()
            C=L.boundary(C,Z)
            L.E=eye(L.dim);L.out=C;L.outconn=H
        else:H,C=L.advance(C,Z,drop)
        if show:print('dim',C.nrows(),flush=True)
        if k<start:continue
        if k in (3,4):
            from v20jetF13_pack import compress
            A=compress(A,L)
        if len(A)*C.nrows()>limit:raise ArithmeticError('stage limit')
        A=forward(A,L,show)
        if k>=2:write(ck+str(k+1),A)
    L.out=zero(L.dim,1)
    L.outconn={f:None for f in H if not deg(f)[x]}
    from v20jetF13_terminal import reduce_last
    h=reduce_last(A,L,show)
    write(ck+'last',{(1,):h})
    print('last reduced',round(time.monotonic()-since,2),flush=True)
    v=close(L,C,Z,h,show=show)
    S=normalise(v,6)
    print(i,col,S,flush=True)
    row={str(j):str(v)for j,v in S.items()if v}
    path=results/'v20jetF13_fifth.json'
    old=json.loads(path.read_text(encoding='utf8'))if path.exists()else []
    recs=cases(col)[(13,15),(0,1,3),(5,)]
    Q0=dict(I=[13,15],J=[5],edges=[0,1,3],color=col,count=len(recs),id=recs[0][-1],b=row)
    old=[r for r in old if r['color']!=col]+[Q0]
    path.write_text(json.dumps(sorted(old,key=lambda r:r['color']),indent=1)+'\n',encoding='utf8')
    return row

if __name__=='__main__':
    import sys
    compute(2,int(sys.argv[1])if len(sys.argv)>1 else 4,
            start=int(sys.argv[2])if len(sys.argv)>2 else 0,
            stop=int(sys.argv[3])if len(sys.argv)>3 else 6)
