"""Hard loop integration and geometric jet. See derivations/v20r10.md."""
from v20r10_source import *
from math import factorial as fac,prod,comb
from itertools import combinations
from flint import fmpq_mpoly_ctx as Ctx, fmpq_series as Series
from v20rvjet_rat import b as B, poch
# p=xy is multiplied back later. Variables x,y,r,A=x+y,C=x+r,G=y+r.
C=Ctx.get(tuple('pqfxyracgb'))
p,q,f,x,y,r,a,c,g,b=C.gens()
one=C.constant(1);zero=C.constant(0)
mask=(1,2,4,3,5,6)
exp=(x,y,r,a,c,g)
h={m:s for m,s in zip(mask,exp)};h[7]=one
J={3:p,5:q,6:f,7:p+q+f}
pad=15
L=6 # b^2 times loop through b^3 for b^-1 angular and b^-2 Euler
@lru_cache(None)
def beta_order(a,d,t):
    v=poch(a,1)*poch(d,1)*poch(t,-1)/poch(a+d,2)*B**2
    assert v.val()>=0
    shift=next(i for i,w in enumerate(v.v.coeffs())if w)
    return (Series(v.u.coeffs()[shift:],prec=L)/Series(v.v.coeffs()[shift:],prec=L)).coeffs()
@lru_cache(None)
def sh(M,v):
    # Terms from one chain side. Its masses are strictly monotone.
    if len(M)==1:return ((0,1+v[0],(0,)*6,1),)
    out=[]
    for i,mi in enumerate(M):
        s=prod(fac(k)for k in v)
        rows=[(v[i],(0,)*6,s)]
        for j,mj in enumerate(M):
            if j==i:continue
            diff=mi^mj
            assert diff and diff<8
            # On U, larger mask means smaller mass.
            sg=1 if (mj>mi)==(mi>=8)else -1
            work=[]
            for k,vec,y0 in rows:
                for l in range(k+1):
                    n=1+v[j]+l
                    arr=list(vec)
                    if diff!=7:arr[mask.index(diff)]-=n
                    work.append((k-l,tuple(arr),y0*comb(v[j]+l,l)*sg**n*(-1)**l))
            rows=work
        out.extend((i,k+1,V,s//fac(k))for k,V,s in rows)
    return tuple(out)
@lru_cache(10000)
def coeff(N,nu,u,padding=pad):
    d=sum(m<8 for m in N)
    D=defaultdict(lambda:defaultdict(Q))
    a=sum(nu[:d])+d-u
    e=sum(nu[d:])+len(N)-d-u
    for i,l,X,t in sh(N[:d],nu[:d]):
        for j,m,Y,z in sh(N[d:],nu[d:]):
            w=(N[i]^N[d+j])&7
            if not w:continue
            k=l+m-u-a-e
            A=[r+s+padding for r,s in zip(X,Y)]
            if w!=7:A[mask.index(w)]-=k
            assert min(A)>=0
            vec=(0,0,0,*A)
            for h,q0 in enumerate(beta_order(a,e,k)):
                if q0:D[w][vec+(h,)]+=q0*(t*z)
    return {w:C.from_dict(dict(V))for w,V in D.items()}
def inc(nu,i,j):
    w=list(nu);w[i]+=1;w[j]+=1
    return tuple(w)
def contract0(record):
    G,_,_,_,E,N,*_=record['lane'];E=tuple(E);N=tuple(N)
    tab=defaultdict(dict)
    for col,n,i,j,k,X,Y,Z,u,*v in record['rows']:
        assert n>=-1
        nu=tuple(v[:-3]);h,t,z=v[-3:]
        tab[col,n,u,nu][i,j,k,X,Y,Z,0,0,0,h]=Q(t,z)
    tab={k:C.from_dict(T)for k,T in tab.items()}
    pairs=[(i,j,J[m])for i,j in combinations(range(len(N)),2)if (m:=(N[i]^N[j])&7)in J]
    for (col,n,u,nu),T in list(tab.items()):
        if n<0:
            for i,j,s in pairs:
                key=(col,0,u+1,inc(nu,i,j))
                tab[key]=tab.get(key,zero)-T*s
    out=defaultdict(lambda:zero)
    for (col,n,u,nu),T in tab.items():
        if not T:continue
        for w,A in coeff(N,nu,u).items():
            out[col,n,w]+=T*A
    return {k:v for k,v in out.items()if v}
def compress(T):
    D=T.to_dict()
    V={tuple(map(int,k)):y0 for k,y0 in D.items() if k[-1]<L}
    if not V:return {},()
    A=tuple(min(i)for i in zip(*V))
    K=C.from_dict({tuple(j-i for i,j in zip(A,k)):v for k,v in V.items()})
    S=K.compose(p,q,f,x,y,r,x+y,x+r,y+r,b)
    return S.to_dict(),A
def jet(E,out):
    D=defaultdict(lambda:defaultdict(lambda:zero))
    # Universal Lagrange factor and external hard denominator shifts.
    for (col,n,w),A in out.items():
        T=D[col,n,w]
        T[0]+=A
        if n<0:
            T=D[col,0,w]
            T[0]-=A*(6+7*b)*(p+q+f)
            T[1]+=A*(2+2*b)*(p+q)
            T[2]+=A*(2+2*b)*(p+f)
            for m in E:
                if m&8 and (m&7)in J:T[m&7]-=A*J[m&7]
    for k,v in D.items():
        A=prod((h[m]for m in v if m),start=one)
        T=sum((P*(A//h[m] if m else A)for m,P in v.items()),zero)
        V,X=compress(T)
        if not V:continue
        t=tuple(s+int(m in v)+E.count(m+8)for s,m in zip((pad,)*6,mask))
        c,n,w=k
        for coeffs,y0 in V.items():
            i,j,l,*rest=tuple(int(i+j)for i,j in zip(X,coeffs))
            K=tuple(z-t0 for z,t0 in zip(rest[:-1],t))
            yield [c,n,w,i-E.count(3),j-E.count(5),l-E.count(6),E.count(7),*K,rest[-1],int(y0.p),int(y0.q)]
def output(i):return results/'v20r10_loop'/f'{i:03}.json.gz'
def produce(lo=0,hi=425):
    t=time.perf_counter()
    for i in range(lo,hi):
        if output(i).exists():continue
        rec=read(path(i));E=rec['lane'][4];N=rec['lane'][5]
        tab=contract0(rec)
        rows=list(jet(E,tab))
        print(i,rec['lane'][0],len(rec['rows']),sum(map(len,tab.values())),len(rows),round(time.perf_counter()-t,2),flush=True)
        write(output(i),dict(lane=rec['lane'],rows=rows))
        if i%4==3:coeff.cache_clear()
if __name__=='__main__':produce(*map(int,sys.argv[1:]))

