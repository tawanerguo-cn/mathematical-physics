"""Integrate all scaled Schwinger parameters and reduce unscaled ones to one Gauss function."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1single_poly import *
from v20rvjet_rat import R,b,poch,put,Series
from v20backneg_euler import euler
LOW=-6
HIGH=3
C,H,T,_=scope(0)
def ring(r):
    if not r:return C.constant(0)
    k=next(i for i,x in enumerate(r.v.coeffs())if x)
    assert r.val()>=LOW,(r,r.val())
    s=Series(r.u.coeffs(),prec=k+HIGH+1)/Series(r.v.coeffs()[k:],prec=k+HIGH+1)
    return C.from_dict({(0,0,i-k-LOW):z for i,z in enumerate(s.coeffs())if z and i<=k+HIGH})
@cache
def geom(M,U):
    F=shape(M,U)[0]
    A=tuple(i for i,t in enumerate(U)if not t)
    v=tuple(i for i,t in enumerate(U)if t)
    i,j,m=next((i,j,m)for i,j,m in F if m in (6,9))
    assert (i,j)==(A[0],A[-1])and len(A)in (2,3)
    trans=m==6
    R0=[]
    for a in v:
        labels={h+k-a:(swap(base[q])if trans else base[q])for h,k,q in F if a in (h,k)}
        g=next(t for t in (i,j)if t in labels)
        assert len(labels)==len(A)-1
        d=-1
        if len(A)==3:
            w=sub(labels[A[1]],labels[g])
            assert w in [unit(4,0),unit(4,2)],w
            d=w.index(1)^2 # z=1-r in u0 + r u1
        R0.append((a,int(g==j),labels[g],d))
    return A,R0,trans
@cache
def pf(n,m):
    if not n:return ((1,m,1),)
    if not m:return ((0,n,1),)
    return tuple([(0,k,comb(n+m-k-1,m-1))for k in range(1,n+1)]+[(1,k,comb(n+m-k-1,n-1))for k in range(1,m+1)])
@lru_cache(32768)
def moment(L,k,x,y,n,m,z0,z1):
    h=poch(L,-1)
    D={}
    # Integrate over the remaining unit simplex. x,y already contain the -L powers.
    if not n and not m:
        t=poch(x+1,1)*poch(y+1,1)/poch(x+y+k+3,2)
        if k>=0:t*=factorial(k)
        return ((-1,Z,ring(h*t)),)
    for side,N,c in pf(n,m):
        i,j=(y,x)if side else(x,y)
        z=z1 if side else z0
        assert z in (0,2)
        w=h*c*poch(i+k+2-N,1)*poch(j+1,1)/poch(x+y+k+3-N,2)
        for (slot,r,s),t in euler(0,k,i,-N).items():
            p=(r,0,s,0)if not z else(s,0,r,0)
            put(D,(z if slot else -1,p),w*t)
    return tuple((slot,p,ring(v))for (slot,p),v in D.items()if v)
@lru_cache(50000)
def simplex(M,U,L,nu):
    A,V,trans=geom(M,U)
    ends=[0,0];dirs=[-1,-1]
    beta=1;p=Z
    for a,j,r,d in V:
        n=nu[a]+1;beta*=factorial(n-1);L-=n
        p=sub(p,mul(r,n));ends[j]+=n
        assert dirs[j]in (-1,d)
        dirs[j]=d
    p=sub(p,mul(base[9],L))
    i,j=nu[A[0]]-L,nu[A[-1]]-L
    if len(A)==2:
        i-=ends[0];j-=ends[1];ends=[0,0];k=-1
    else:k=nu[A[1]]
    if all(ends):assert dirs[0]!=dirs[1]
    terms=moment(L,k,i,j,*ends,*dirs)
    return p,beta,terms
def reduce(a,b):
    tic=time.monotonic();Q0={};n=0
    for (M,U,c,L),p,P0 in read(a,b):
        by=defaultdict(dict)
        for d,w in P0.terms():
            q=tuple(map(int,d))
            by[q[3:]][q[:3]]=w
        trans=geom(M,U)[-1]
        if trans:p=swap(p)
        for nu,items in by.items():
            W=C.from_dict(items);n+=1
            if trans:W=W.compose(H[1],H[0],T)
            r,m,terms=simplex(M,U,L,nu)
            for slot,s,g in terms:join(Q0,(c,slot),add(add(p,r),s),W*g*m,H)
    print('simplex',a,b,n,len(Q0),sum(len(w)for p,w in Q0.values()),moment.cache_info(),round(time.monotonic()-tic,1),usage(),flush=True)
    return Q0
def write():
    data={}
    for a,b in ranges():
        if not path(a,b).exists():continue
        for key,(p,r)in reduce(a,b).items():join(data,key,p,r,H)
    rows=[]
    for (c,s),(p,V)in sorted(data.items()):
        W=C.from_dict({tuple(map(int,q)):w for q,w in V.terms()if int(q[2])<=HIGH-LOW})
        if not W:continue
        p,W=clean(p,W,H)
        lo=min(int(m[2])for m in W.monoms())+LOW
        print('block',c,s,p,len(W),lo,flush=True)
        rows.append([c,s,p,[[list(map(int,k)),str(v)]for k,v in W.terms()]])
    dest=results/'v20backr1single_euler.json'
    dest.write_text(json.dumps(dict(low=LOW,high=HIGH,rows=rows,ranges=[(i,j)for i,j in ranges()if path(i,j).exists()]),separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':write()
