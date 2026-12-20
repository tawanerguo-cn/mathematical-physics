"""Recover the three regular-singular blocks after the opposite edge reduction."""
from v20rb14_regular import *
from v20master_rr import collect,evaluate

def encoded(W):
    out={}
    for q,v in W.items():
        t=defaultdict(lambda:defaultdict(dict))
        for (a,b,c),w in v.terms():t[int(c)][int(b)][int(a)]=w
        out[q]={k:{j:AP([p.get(i,0)for i in range(max(p)+1)])for j,p in D.items()}for k,D in t.items()}
    return out

def compile9(T):
    ctx.prec=max(800,ctx.prec)
    *spec,W,F,R=pre(T)
    return *spec,encoded(W),encoded(F),encoded(R)

def results9(h,T,N,polar_fn=None):
    tags,pk,meta,spec,pref,(g0,g1,z),W,F,R=T
    eta=2*h+1
    d0,d1,s0,s1,p1,off,j0=meta
    wt=polar_scale(h,meta) if polar_fn is None else polar_fn[0](h,meta)
    def assemble(M,rows,scale,shift):
        T=defaultdict(dict)
        for (i,n),v in rows.items():
            idx,c,a,s=tags[i]
            for l,w in enumerate(v.coeffs()):
                if not w.is_zero():T[j0+shift+l,0,a,s,0][(idx,c),n]=w*scale
        return M,T,off
    def values(table):
        for q,v in table.items():
            for k,row in v.items():
                p=AP([row[i](h)if i in row else C(0)for i in range(max(row)+1)])
                yield q,k,p
    cols=defaultdict(lambda:AP([]))
    if not W:pass
    elif polar_fn is None:
        for q,k,v in values(W):
            idx=6+pk[0]-q[0]
            assert idx in (6,7)
            cols[k,idx]+=v*mult(eta,q[0])
        yield assemble(polar(h,pk,N),cols,wt,0)
    else:
        for q,k,v in values(W):
            cols[k,6+q[0]]+=v
        yield assemble(polar_fn[1](h,pk,N),cols,wt,-1)
    p0,p1,s0,s1,d0,d1=pref
    k0,p,n,a,b,d=spec
    assert p==p0 and a+b==s0 and d==d0
    weight=wt/(mult(2*h+1+p0,p1-p0)*mult(2*h+s0,s1-s0)*mult(3*h+d0,d1-d0))
    K=eta+k0
    A=[(1,),(K,1),(K*(K+1),2*K+1,1)]
    cols=defaultdict(lambda:AP([]))
    for q,k,v in values(F):
        for j,t in enumerate(A[q[0]-k0]):cols[k,j+3]+=v*t
    shift=d0-d1-1
    yield assemble(fundamental(h,spec,N),cols,weight*mult(eta,k0),shift)
    t1=max(q[0]for q in R)+p
    face=(p,n,a,s0,t1)
    M=master(h,face,N)
    lower=contig(h,face,M)
    cols=defaultdict(lambda:AP([]))
    B=mult(h,a)*mult(h,b)/mult(2*h,s0)
    @cache
    def line1(j):
        t=4*h+2+j+p
        f=mult(eta,j)*B/(t-1)
        r=defaultdict(dict)
        for (l,i),v in lower(p,n,a,s0,j+p).items():r[i][l]=v*f
        return {i:AP([v.get(k,0)for k in range(max(v)+1)])for i,v in r.items()}
    for q,k,v in values(R):
        assert q[1:]==(p0,1,a,b)
        for j,y in line1(q[0]).items():cols[k,j]+=v*y
    yield assemble(M,cols,weight/mult(2*h+g0,g1-g0+1),shift-z)

def transfer9(h,T,N,angles=('0.5',),shift=None):
    ctx.prec=max(770,ctx.prec);h=h.mid()
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for base,G,offset in results9(h,T,N):
        vals=outer_fast(base,G,offset,h,N,angles,shift or '1e-24',reg='1e-17' if N<210 else '1e-21')
        for k,r in vals.items():
            for j,v in r.items():out[k][j]+=v
    return out

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(497,)
    st=time.monotonic();T=data_extra(ids)
    tab=compile9(T)
    ctx.prec=770
    h=C('1.043')
    print('compiled',time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),h-1,140)
    for N,shift in [(176,'1e-12'),(220,'1e-16')]:
        V=transfer9(h,tab,N,('0.5','M1'),shift)
        for k,r in V.items():print(k,r['0.5'].str(16),(r['M1']/ref[k][1]-1).str(9))
        print(time.monotonic()-st,flush=True)
