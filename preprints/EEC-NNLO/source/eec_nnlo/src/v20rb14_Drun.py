"""Three components after polynomial cancellation at the D pole."""
from v20rb14_Dred import *
from v20rb14_Dshift import basisD,shiftD
from v20rb14_DE import regularE
from v20rb14_polar import encoded,pre,results9,collect,evaluate,outer_fast
from v20rb9_run import run

def prepareD(T,verbose=True):
    info,V,V1,E,Y=reduced(T,verbose)
    tag,off,j0,p0,pm,a0,b0,nmax=info
    t0=time.monotonic()
    assert all(k>=p0 for k,p,n,a,b,d,j in V)
    F=defaultdict(zero,V1)
    for (k,p,n,a,b,d,j),v in V.items():
        v=v*H(2,1+p0,k-p0)
        if j>=0:F[k,p,n,a,b,d,j]+=v
        else:
            for i in range(1-j):
                for u in range(i+1):
                    F[k,p,n+i,a,b,d+u,0]+=v*comb(-j,i)*comb(i,u)*(-xx)**u
    F=clean(F)
    T=defaultdict(zero)
    N=max(q[2]for q in F)
    for (k,p,n,a,b,d,j),v in F.items():
        v=v*l**(N-n)
        for r in range(n):T[k-r,p,1,a,b,d-n+1,j]+=v*comb(n-1,r)*(-1)**(n-1-r)
    T=clean(T)
    top=max(q[0]for q in T)
    if verbose:print('ordinary',len(T),sum(len(v)for v in T.values()),top,time.monotonic()-t0,flush=True)
    q={key:v*H(2,1+key[0],top-key[0])for key,v in T.items()}
    return (info,top,E,Y),(tag,off,j0-N+1,q)

def compileD(T,verbose=True):
    ctx.prec=max(ctx.prec,945)
    (info,top,E,Y),rows=prepareD(T,verbose)
    *meta,W,F,R=pre(None,verbose,rows)
    return info,top,encoded(E),encoded(Y),(*meta,encoded(W),encoded(F),encoded(R))

def vals(table,h):
    for q,t in table.items():
        for k,vs in t.items():
            yield q,k,AP([vs[i](h).mid()if i in vs else C(0)for i in range(max(vs)+1)])

def output(rows,tags,wt,j0):
    G=defaultdict(dict)
    for (g,j),p in rows.items():
        idx,c,a,s=tags[g]
        for n,r in enumerate(p.coeffs()):
            if not r.is_zero():G[j0+n,0,a,s,0][(idx,c),j]=(r*wt).mid()
    return G

def projD(info,Y,h,N,debug):
    tag,off,j0,p0,pm,a0,b0,nmax=info
    d0=min(d for d,k in Y)
    deg=max(d-d0+k for d,k in Y)
    shift=pm+1+b0-d0
    reg=C('1e-20'if N<220 else'1e-25') if 3<=shift<=deg else C(0)
    spec=pm,a0,b0+reg,d0
    if debug:print('D basis',pm,a0,b0,d0,deg,shift,flush=True)
    F=basisD(h,spec,N)
    red=shiftD(h,spec,F)
    st={q:red(q[1],q[0]-d0)for q in Y}
    m=min(v.x for v in st.values())
    n=min(v.j for v in st.values())
    cols=defaultdict(lambda:AP([]))
    from v20rb7_48red import monomial
    for q,g,v in vals(Y,h):
        j=st[q]
        t=v*monomial(j.x-m,j.j-n)
        for i,u in enumerate(j.row):
            if u:cols[g,i]+=t*u
    return F,output(cols,tag,mult(2*h+1,p0),j0-nmax+m),off+n


def projectE(info,rows,h,N,debug=False,grouped=False):
    tags,off,j0,p0,*_=info
    eta=2*h+1
    plain={q:v for q,v in rows.items()if not q[1]}
    mixed={q:v for q,v in rows.items()if q[1]}
    wt=mult(eta,p0)
    if plain:
        d1=max(q[-1]for q in plain)
        n1=max(q[2]for q in plain)
        d=3*h+d1
        U=Sys(Mat([[0,0],[1,-d]]),Mat([[0,0],[-1,0]]),Mat([[1],[half.hypgeom_2f1(1,d,d+1)/d]]))
        X=AP([1,-1]);L=AP([0,1])
        @cache
        def line(n,k):
            if n==1:
                if k==d1:return AP([]),AP([1])
                a,b=line(n,k+1)
                return X*a+1/(3*h+k),X*b
            a,b=line(n-1,k)
            scale=(n-1-3*h-k)/(n-1)
            return L*a*scale+1/C(n-1),L*b*scale
        groups=defaultdict(lambda:AP([]))
        for (p,i,n,a,b,k),g,v in vals(plain,h):
            f=mult(h,a)*mult(h,b)/mult(2*h,a+b)*factorial(n-1)/mult(eta+p-n,n)
            groups[n,k,g]+=v*f
        out=defaultdict(lambda:AP([]))
        for (n,k,g),v in groups.items():
            for j,z in enumerate(line(n,k)):
                out[g,j]+=v*z*L**(n1-n)
        yield U,output(out,tags,wt,j0-n1+1),off
    if mixed and grouped:
        from v20rb14_DEbatch import batch
        vals1=defaultdict(dict)
        for q,g,v in vals(mixed,h):vals1[q][g]=v
        G,out=batch(h,vals1,N,debug)
        yield G,output(out,tags,wt,j0),off
    elif mixed:
        G,red=regularE(h,mixed,N,debug)
        out=defaultdict(lambda:AP([]))
        vals1=defaultdict(dict)
        for q,g,v in vals(mixed,h):vals1[q][g]=v
        for q,row in vals1.items():
            for j,z in enumerate(red(q)):
                for g,v in row.items():out[g,j]+=v*z
        yield G,output(out,tags,wt,j0),off

def transferD(h,tab,N,angles=('0.5',),shift=None,debug=False,grouped=False,outer_fn=None):
    ctx.prec=920 if N<230 else 1100
    st=time.monotonic()
    info,top,E,Y,reg=tab
    h=h.mid()
    def pieces():
        yield projD(info,Y,h,N,debug)
        yield from projectE(info,E,h,N,debug,grouped)
        div=mult(2*h+1+info[3],top-info[3])
        for F,G,off in results9(h,reg,N):
            yield F,{q:{k:v/div for k,v in row.items()}for q,row in G.items()},off
    ans=defaultdict(lambda:defaultdict(lambda:C(0)))
    for F,G,off in pieces():
        if debug:print('block',F.A.nrows(),len(G),off,time.monotonic()-st,flush=True)
        z=(outer_fn or outer_fast)(F,G,off,h,N,angles,shift or '1e-23',reg='1e-17'if N<230 else'1e-21')
        for k,row in z.items():
            for a,v in row.items():ans[k][a]+=v
        if debug:print('end',[(k,Y0[angles[0]].str(12))for k,Y0 in z.items()],time.monotonic()-st,flush=True)
    return ans

def fast(h,tab,N,angles=('0.5',),shift=None,debug=False):
    from v20rb14_Douter import block
    return transferD(h,tab,N,angles,shift,debug,True,block)

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(243,)
    T=data_extra(ids)
    if ids==(243,):T=[(i,e,[r for r in s if r[0]==4])for i,e,s in T]
    t0=time.monotonic()
    info,top,E,Y,reg=compileD(T)
    print('compile',time.monotonic()-t0,flush=True)
    h0=C('1.043')
    F,G,o=projD(info,Y,h0,225,True)
    print('projection',len(G),o,time.monotonic()-t0,flush=True)

