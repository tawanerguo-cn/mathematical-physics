"""Positive Euler rays for the central contribution, z integrated last."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backm2_Cforms import *
from v20raypush import Stage,forward,vectors,coefficients,ring,Set,Mat,add,MZV
from v20rayaudit import audit
import sympy as sp

@cache
def common(ix2,g):
    top=[-1,-1,-1,1];bot=[2,-2]
    if ix2:top+=[1,1];bot+=[2]
    if g:top+=[2,1,-2];bot+=[-1,3]
    else:top+=[-2];bot+=[-1]
    assert sum(top)-sum(bot)==-3
    return reg(tuple(sum(x**i for x in top)-sum(x**i for x in bot)for i in range(2,7)))
@cache
def geo(key):
    tag,i,j,mix=key
    z,x,a,c=ring().gens()[:4]
    F=[(z,i),(1+z,j)]
    order=[]
    if mix:
        order+=[1]
        F.extend([(x,0),(1+x,-2),(1+x+x*z,1)])
    if tag!='G':
        order+=[2]
        F.append((a,-1))
        if tag!='A':
            order+=[3]
            F.append((c,0))
        if tag=='A':U,T=1+a+z,1+a
        if tag=='P':U,T=1+a+z+z*c,(1+a)*(1+c)
        if tag=='F':U,T=a+z*c+(1+z)**2,a*c+z*a+c
        F.extend([(U,-3),(T,2)])
    D={}
    for p,q in F:add(D,p,Mat([[q]]))
    S=Set(D)
    rows=[]
    for p,q in F:
        w,v=S.product([(p,1)])
        assert w==1
        rows.append(v)
    return D,tuple(order+[0]),tuple(zip(*rows))

@cache
def mz(n):return MZV(n)

def push(key,data,stop=-2,verbose=False,other=False):
    D,order,shape=geo(key)
    if other and 1 in order:order=order[1:-1]+(1,0)
    d=len(order);T=defaultdict(lambda:defaultdict(P))
    for (c,n,*v),p in data.items():
        if key[0]=='A':del v[-3]
        assert len(v)==len(shape[0])
        T[c,n][tuple(sum(i*j for i,j in zip(r,v))for r in shape)]+=p
    lo=min((next(j for j,u in enumerate(p.coeffs())if u)for a in T.values()for p in a.values()if p),default=99)
    N=8+d+stop-lo
    if N<0:return {},[]
    Z=mz(N);C=Z.base
    rows={u:vectors({v:s.right_shift(lo)for v,s in h.items()if s},N)for u,h in T.items()}
    if verbose:
        print('chart',key,order,len(data),N,flush=True)
        Q0=audit(D,{k for h in rows.values()for k in h},list(order),False)
        print('unshifted',[r for r in Q0 if r[1]==0 and r[2]<=0],flush=True)
    ranks=[]
    for i,k in enumerate(order):
        L=Stage(D,order[i:])
        if k==0 and any(q!=1 for a in L.flags for j,q in a):
            from v20last import eye,zero,close
            L.E=eye(L.dim);L.out=zero(L.dim,1);L.outconn={}
            T={}
            for (c,n),a in rows.items():
                if not a:continue
                v=forward(a,L)
                if not v:continue
                assert list(v)==[()]
                for j,r in enumerate(close(L,C,Z,v[()])):
                    if r:T[c,n,j+stop-N]=r
            return T,ranks+[L.dim]
        D,C=L.advance(C,Z)
        rows={u:forward(a,L)for u,a in rows.items()if a}
        ranks.append(C.nrows())
        if verbose:print(k,C.nrows(),len(D),sum(len(h)for h in rows.values()),flush=True)
    T={}
    for (c,n),a in rows.items():
        if not a:continue
        assert list(a)==[()]
        h=coefficients(a[()],C,Z,N)
        for j,v in enumerate(h):
            if v:T[c,n,j+stop-N]=v
    return T,ranks

def dest(ix,stop,other=False):
    p=results/'v20backm2_dp'
    p.mkdir(exist_ok=True)
    return p/f'center{ix}_{-stop}{"a"if other else""}.json'
def solve(ix,stop,verbose=False,other=False):
    t0=time.monotonic();out=defaultdict(int);geo_stats=[]
    T=form(ix,stop)
    for key,data in T.items():
        Q0,ranks=push(key,data,stop,verbose,other)
        geo_stats.append([key,len(data),ranks])
        U=common(ix==2,key[0]=='G')
        for (c,n,j),v in Q0.items():
            for k in range(1+stop-j):
                out[c,n,j+k]+=v*U[k]
    rows=[[*k,str(sp.expand(v))]for k,v in sorted(out.items())if sp.expand(v)]
    write(dest(ix,stop,other),dict(index=ix,stop=stop,charts=geo_stats,terms=rows))
    print(ix,stop,len(T),len(rows),min((r[2]for r in rows),default=0),round(usage()[1]),round(time.monotonic()-t0,2),flush=True)

if __name__=='__main__':
    stop=int(sys.argv[1]);alt='alt'in sys.argv;verbose='show'in sys.argv
    for ix in [int(v)for v in sys.argv[2:]if v.isdigit()]or IDS:
        if not dest(ix,stop,alt).exists()or verbose:solve(ix,stop,verbose,alt)
