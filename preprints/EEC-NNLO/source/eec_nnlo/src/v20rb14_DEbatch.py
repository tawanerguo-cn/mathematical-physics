"""Batch the two Euler reductions for e^(-P) g^(-i) before contiguous shifts."""
from v20rb14_DE import regularE,join
from v20rv_fuchs import Sys,eye,stack,blocks,Mat,C
from flint import acb_poly as AP
from collections import defaultdict
from math import comb
from functools import cache

def batch(h,rows,N,debug=False):
    """Input rows are polynomials in L, indexed by q and tag, as in projectE."""
    base,avg,(pmax,d0,m,n0,c0,rmax,reg)=regularE(h,rows,N,debug,kernel=True)
    eta=2*h+1
    if debug:print('batch',pmax,d0,m,n0,c0,rmax,flush=True)
    a0=3*h+d0+reg
    b0=eta+c0+3*reg
    c1=n0+2*reg
    I=eye(2)
    v=base.euler(a0+m,1,N).v
    F=Sys(blocks(base.A,0*I,I,-(a0+m)*I),blocks(base.B,0*I,0*I,0*I),
          stack(base.v,Mat(v.tolist()[:2])))
    G=F.euler(c1+rmax,b0,N)
    X=AP([0,1]);L=AP([1,-1])
    @cache
    def factor(p,i,a,b):
        # avg is a polynomial in 1/(1-s), not in s.
        def natural(P):
            return sum((L**(pmax-p-k)*v for k,v in enumerate(P.coeffs())),AP([]))
        return tuple((j,r,u)for j,P in enumerate(avg(i,a,b))
                     for r,u in enumerate(natural(P).coeffs())if not u.is_zero())
    def zero2():return [AP([]),AP([])]
    def zero4():return [AP([])for j in range(4)]
    def mul(row,M):
        return [sum((t*a for t,a in zip(row,col)if t and not a.is_zero()),AP([]))for col in M]
    def cols(M):return list(zip(*M.tolist()))
    def add(dst,src,t=1):
        for j,p in enumerate(src):dst[j]+=p*t
    # The factor s^r=(x y u)^r shifts both integration indices.
    Y=[defaultdict(zero2)for j in range(m+1)]
    R=[defaultdict(zero4)for j in range(rmax+2)]
    for q,rw in rows.items():
        p,i,n,a,b,d=q
        power=p+i-n-c0
        for tag,v in rw.items():
            w=v(L)
            for j,r,t in factor(p,i,a,b):
                Z=w*t*X**r
                T=Y[d-d0+r]
                for k in range(power+1):
                    T[n-n0+r+k,tag][j]+=Z*(comb(power,k)*(-1)**k)
    for k in range(m):
        V=(base.A+(a0+k)*I).inv()
        U=V*(base.A+base.B+(a0+k+1)*I)
        cv=cols(V);cu=cols(U)
        for (j,tag),row in Y[k].items():
            r=mul(row,cv)
            add(R[j][tag],r)
            add(R[j+1][tag],r,-X)
            add(Y[k+1][j+1,tag],mul(row,cu),X)
        Y[k].clear()
    for (j,tag),row in Y[m].items():
        R[j][tag][2]+=row[0]
        R[j][tag][3]+=row[1]
    I=eye(4)
    for k in range(rmax):
        V=(F.A+I*(c1+k)).inv()
        A=I+b0*V;B=I+V*(F.B+I);U=B+b0*V
        ca,cb,cu=map(cols,(A,B,U))
        for tag,row in R[k].items():
            add(R[k+1][tag],mul(row,ca))
            add(R[k+1][tag],mul(row,cb),X)
            add(R[k+2][tag],mul(row,cu),-1 if k==rmax-1 else -X)
        R[k].clear()
    A=F.A+(c1+rmax)*I
    V=(A+F.B+b0*I).inv()
    ca,cb=map(cols,(V*A,V*F.B))
    out={}
    for tag in R[rmax].keys()|R[rmax+1].keys():
        row=R[rmax+1][tag]
        a=R[rmax][tag]
        add(a,mul(row,ca),X)
        b=mul(row,cb)
        for j,p in enumerate(a):out[tag,j]=p(L)
        for j,p in enumerate(b):out[tag,j+4]=-p(L)*X
    return G,out

def check(h,t,N=224,cnt=None):
    from v20rb14_Drun import vals
    from flint import ctx
    from time import monotonic
    ctx.prec=920
    mixed={q:v for q,v in t[2].items()if q[1]}
    if cnt is not None:mixed=dict(list(mixed.items())[:cnt])
    rows=defaultdict(dict)
    for q,g,v in vals(mixed,h):rows[q][g]=v
    t=monotonic()
    G,D=batch(h,rows,N,True)
    print('batch seconds',len(D),monotonic()-t,flush=True)
    t=monotonic()
    F,red=regularE(h,mixed,N)
    U=defaultdict(lambda:AP([]))
    for q,r in rows.items():
        for j,z in enumerate(red(q)):
            for g,v in r.items():U[g,j]+=v*z
    assert set(U)==set(D)
    err=max(float(abs(a))for k,p in U.items()for a in (p-D[k]).coeffs())
    print('single seconds',monotonic()-t,'absolute error',err,flush=True)
    assert err<1e-70
    return err

if __name__=='__main__':
    from v20rb14_Dcache import cached
    import sys
    t=cached(sys.argv[1])
    n=int(sys.argv[2])if len(sys.argv)>2 else None
    for h in (C('1.043'),C('1.0012','.0009')):check(h,t,cnt=n)

