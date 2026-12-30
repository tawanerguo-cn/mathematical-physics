"""Forward RV hard jets, computed only through the double pole."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_source import *
if __name__=='__main__' and sys.argv[1]=='source':
    produce(0,425,int(sys.argv[2])if len(sys.argv)>2 else 2)
import v20r10_loop as H,v20r10_plane as P,v20r10_sum as S
from v20r10_any import raising,geometric
from v20r10_loop import C,p,q,f,x,y,r,a,c,g,b,h,Series,mask,inc,zero,coeff
from v20rfseven_guard import usage
from math import prod
# b^5 normalization and terms up to b^3 after the rational shifts.
cap=4
BMAX=b**cap
def local():
    H.L=P.L=S.L=cap
    H.coeff.cache_clear();H.beta_order.cache_clear();P.reduce.cache_clear()
def cutoff(T):
    return T%BMAX if T else T
def push(stack,t):
    if not t:return
    while stack and len(stack[-1])<=2*len(t):t+=stack.pop()
    if t:stack.append(t)
def expanded(N,raw,Ntop):
    # exp(-tau F_1) monomials on two simplex indices.  The auxiliary power
    # is increased along with the two alphas at every differentiation.
    ops=raising(N)
    partial=defaultdict(lambda:zero)
    for n,T in sorted(raw.items()):
        P0={key:C.from_dict(X)for key,X in T.items()}
        T.clear()
        for degree in range(Ntop-n+1):
            next0=defaultdict(lambda:zero)
            for (col,u,nu),M in P0.items():
                if not M:continue
                partial[col,n+degree,u,nu]+=M
                if n+degree<Ntop:
                    for i,j,z in ops:next0[col,u+1,inc(nu,i,j)]+=M*z/(degree+1)
            P0=next0
    return partial
def loopfast(record,top,padding,post=True):
    assert top<=record['top']
    N=tuple(record['lane'][5])
    raw=defaultdict(lambda:defaultdict(dict))
    for col,n,i,j,k,X,Y,Z,u,*v in record['rows']:
        if n>top or v[-3]>=cap:continue
        nu=tuple(v[:-3]);h0,t,z=v[-3:]
        raw[n][col,u,nu][i,j,k,X,Y,Z,0,0,0,h0]=Q(t,z)
    partial=expanded(N,raw,top)
    stacks=defaultdict(list)
    while partial:
        (col,n,u,nu),T=partial.popitem()
        if T:
            for m,A in coeff(N,nu,u,padding).items():
                push(stacks[col,n,m],T*A if post else cutoff(T*A))
    out={key:cutoff(sum(vals,zero))for key,vals in stacks.items()}
    return {key:A for key,A in out.items()if A}
@lru_cache(100)
def geo(E,top,d):
    G,den=geometric(E,top,d)
    return tuple(map(cutoff,G)),den
def front(E,out,order,padding):
    E=tuple(E)
    if not out:return
    low=min(n for c,n,w in out)
    if low>order:return
    G,den=geo(E,order,order-low)
    V=defaultdict(lambda:zero)
    for (col,n,w),T in out.items():
        if n<=order:V[col,w]+=G[order-n]*T
    e3,e5,e6,e7=map(E.count,(3,5,6,7))
    for (col,w),T in V.items():
        T=cutoff(T)
        if not T:continue
        # FLINT applies the unit-simplex relation p=xy before the plane.
        # Common positive factors in the complement variables are removed.
        A=tuple(min(v) for v in zip(*T.monoms()))[:-1]+(0,)
        M=T//C.from_dict({A:1})
        M=M.compose(x*y,q,f,x,y,r,x+y,x+r,y+r,b)
        D=[int(A[j+3])-padding-den[m]-E.count(m+8)for j,m in enumerate(mask)]
        a0=int(A[0])-e3
        V0=(D[0]+a0+2,D[1]+a0+2,D[2]+1,*D[3:])
        powers=defaultdict(lambda:[Q(0)]*cap)
        for arr,t0 in M.terms():
            _,j,k,X,Y,Z,_,_,_,l=map(int,arr)
            powers[int(j+A[1])-e5,int(k+A[2])-e6,X,Y,Z][l]=t0
        for (i,j,X,Y,Z),v in powers.items():
            X+=V0[0];Y+=V0[1];Z+=V0[2]
            yield col,w,i,j,e7,(X,Y,Z,*V0[3:]),Series(v,prec=cap)
def project(E,out,order,padding):
    T={}
    for col,w,i,j,k,x0,r0 in front(E,out,order,padding):
        for d,t,sw,y0 in P.reduce(i,j,k):
            z=P.sw(P.add(x0,d))if sw else P.add(x0,d)
            key=(col,order,P.rev(w)if sw else w,t,z)
            if key in T:T[key]+=r0*y0
            else:T[key]=r0*y0
    return {k:v for k,v in T.items()if v.length()}
def dest(a,z,order):return results/f'v20r10_poles_v2_{order}'/f'{a:03}-{z:03}.json.gz'
def blocks():
    for i in range(0,425,5):yield i,i+5
def work(top,lo=0,hi=425):
    local();start=time.perf_counter()
    for a,z in blocks():
        if a<lo or a>=hi:continue
        orders=[j for j in range(-1,top+1)if not dest(a,z,j).exists()]
        if not orders:continue
        S0={j:{}for j in orders}
        for i in range(a,z):
            rec=read(path(i,max(top,2)))
            d=H.pad+2*(top+1)
            t=time.perf_counter();out=loopfast(rec,top,d)
            u=time.perf_counter()
            for j in orders:
                P.merge(S0[j],project(rec['lane'][4],out,j,d))
            print(i,rec['lane'][0],len(rec['rows']),sum(map(len,out.values())),[len(S0[j])for j in orders],
                  round(u-t,2),round(time.perf_counter()-u,2),round(time.perf_counter()-start,2),int(usage()[1]),flush=True)
            del out,rec
            if H.coeff.cache_info().currsize>2000:H.coeff.cache_clear()
        for j in orders:
            write(dest(a,z,j),[[*k,[str(q)for q in v.coeffs()[:cap]]]for k,v in S0[j].items()if v.length()])
def combine(order,cross=False):
    local();store0={}
    for a,z in blocks():
        P.merge(store0,{(c,n,w,j,tuple(t)):Series([Q(x)for x in y],prec=cap)for c,n,w,j,t,y in read(dest(a,z,order))})
    W={key:v for key,v in store0.items()if v.length()}
    print('input',order,len(W),int(usage()[1]),flush=True)
    D=S.totals(W,save=False,cross=cross)
    rows=[[colors[c],n,0,t,str(v)]for (c,n,t),v in sorted(D.items())]
    file=results/f'v20r10_n{order}_poles.json'
    if cross or file.exists():
        assert sorted(rows)==sorted(read(file)['terms'])
        write(results/f"v20r10_n{order}_{'cross'if cross else 'direct'}_check.json",
              dict(scope='Independent energy projection starting from the same transverse moments.',
                   chart='r=1-u, y=uv'if cross else 'x=1-u, y=uv',n=order,through_b=-2,
                   aggregated_keys=len(W),matches=len(rows),reference=file.name,terms=rows))
    else:write(file,dict(lanes=len(channels()),n=order,through_b=-2,terms=rows))
    print(rows,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='work':work(*map(int,sys.argv[2:]))
    if sys.argv[1]=='sum':combine(int(sys.argv[2]),'--cross'in sys.argv)





