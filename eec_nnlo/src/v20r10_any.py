"""Coefficient at arbitrary integer z^order, for any subset of the hard rays.
Uses Lagrange inversion directly at this order. No LP/NLP assumptions."""
from v20r10_loop import *
from v20r10_plane import angle,merge
from v20r10_sum import totals
F=p+q+f
def raising(N):
    return [(i,j,-J[m]) for i,j in combinations(range(len(N)),2) if (m:=(N[i]^N[j])&7)in J]
def loop(record,order,padding):
    G,_,_,_,E,N,*_=record['lane'];N=tuple(N)
    raw=defaultdict(lambda:defaultdict(dict))
    for col,n,i,j,k,X,Y,Z,u,*v in record['rows']:
        if n>order:continue
        nu=tuple(v[:-3]);h0,t,z=v[-3:]
        raw[n][col,u,nu][i,j,k,X,Y,Z,0,0,0,h0]=Q(t,z)
    ops=raising(N);d=defaultdict(lambda:zero)
    for n,R in raw.items():
        P0={key:C.from_dict(T)for key,T in R.items()}
        for degree in range(order-n+1):
            R1=defaultdict(lambda:zero)
            for (col,u,nu),T in P0.items():
                if not T:continue
                d[col,n+degree,u,nu]+=T
                if n+degree<order:
                    for i,j,factor in ops:
                        R1[col,u+1,inc(nu,i,j)]+=T*factor/(degree+1)
            if not R1:break
            P0=R1
    out=defaultdict(lambda:zero)
    for (col,n,u,nu),T in d.items():
        if T:
            for w,A in coeff(N,nu,u,padding).items():
                out[col,n,w]+=T*A
    return out
def geometric(E,order,depth):
    # One common denominator (x y ...)^depth for the entire jet.
    M=[(1,p+q,2+order+2*b),(2,p+f,2+order+2*b),(7,F,-6-order-7*b)]
    M.extend((m&7,J[m&7],-E.count(m)) for m in sorted(set(E)) if m&8 and m&7 in J)
    G=[one]+[zero]*depth
    den=Counter()
    for key,A,power in M:
        if key!=7:den[key]+=depth
        H=h[key]
        pol=[];v=one
        for j in range(depth+1):
            pol.append(v*H**(depth-j))
            v=v*A*(power-j)/(j+1)
        G=[sum((pol[j]*G[i-j]for j in range(i+1)),zero)for i in range(depth+1)]
    return G,den
def coefficient(record,order):
    assert order<=record['top']
    E=record['lane'][4]
    low=min((row[1]for row in record['rows']),default=order)
    if low>order:return
    depth=order-low;padding=pad+2*depth
    out=loop(record,order,padding)
    G,den=geometric(E,order,depth)
    V=defaultdict(lambda:zero)
    for (col,n,w),T in out.items():V[col,w]+=G[order-n]*T
    for (col,w),T in V.items():
        tab,X=compress(T)
        for indices,y0 in tab.items():
            i,j,k,*rest=[int(i+j)for i,j in zip(X,indices)]
            K=tuple(z-padding-den[m]-E.count(m+8)for z,m in zip(rest[:-1],mask))
            yield [col,order,w,i-E.count(3),j-E.count(5),k-E.count(6),E.count(7),*K,rest[-1],int(y0.p),int(y0.q)]
def chunks(lo,hi,step=10):
    for i in range(lo,hi,step):yield i,min(i+step,hi)
def job(order,lo=0,hi=425):
    assert 0<=lo<hi<=425
    from v20r10_source import produce
    src=max(order,0)
    base=results/f'v20r10_order{order}'
    V={}
    for i,j in chunks(lo,hi):
        output=base/f'{i:03}-{j:03}.json.gz'
        if not output.exists():
            produce(i,j,src)
            S={}
            for k in range(i,j):
                T=read(path(k,src))
                D=list(coefficient(T,order))
                merge(S,angle(dict(rows=D)))
                print(k,len(D),len(S),flush=True)
                coeff.cache_clear()
            write(output,dict(rows=[[*k,[str(q)for q in v.coeffs()]]for k,v in S.items()if v.length()]))
        merge(V,{(c,n,w,j,tuple(t)):Series([Q(x)for x in y],prec=L)for c,n,w,j,t,y in read(output)['rows']})
    out=totals({k:v for k,v in V.items()if v.length()},False,False)
    word=[[colors[c],n,0,j,str(v)]for (c,n,j),v in sorted(out.items())if v]
    write(base/f'sum_{lo:03}-{hi:03}.json',dict(lo=lo,hi=hi,lanes=channels()[lo:hi],terms=word,order=order))
if __name__=='__main__':job(*map(int,sys.argv[1:]))
