"""Independent elliptic-residue test and genus-two differential projection on all three charts."""
from v8alphabet import *
from v8hermite import pol,add,canonical,pack
from v8trace import embed,extract
def table():
    with gzip.open(root/'results/v8weights.json.gz','rt') as f:raw=json.load(f)
    return {int(m):{c:tuple(map(pol,row)) for c,row in r.items()} for m,r in raw.items()}
def project(w,r,l):
    # W(v)dv -> even(s)ds + odd(s)ds/(2*r2*v+r1-l1*s)
    f=v*v*r[2]+v*(r[1]-l[1]*t)+(r[0]-l[0]*t)
    h=f.derivative(0)
    def rem(n):
        a=I*0
        for c in reversed(n.coeffs()):a=(a*v+c)%f
        return a
    def conj(u):return u-u.derivative(0)*h/r[2]
    n=rem(w[0]*l);d=rem(w[1])
    u=(n*conj(d))%f;norm=extract(d*conj(d)%f)
    a=extract(u+conj(u));b=extract(u.derivative(0))
    assert (a and b)
    return canonical(b,2*r[2]*norm),canonical(a,2*norm)
def vcheck(e,W,tab,K):
    B,M=K
    D=acb_poly(nodes_T(B,arb(e)))
    nums={c:acb_poly(nodes_T(N,arb(e))) for c,N in M.items()}
    worst=arb(0)
    for i in range(3):
        c,G,h,d,V=curves(W,i)
        for j in range(3):
            m,r,l=param(W,i,j)
            x=acb(r(e)/l(e));pts=[]
            if i==0:pts=[(acb(c)-x,acb(1))]
            else:
                a,b,g=h
                u=aa(d,x).sqrt()
                for sign in (1,-1):
                    p=(-aa(b,x)+sign*u)/(2*aa(a,x))
                    pts.append((p,sign*u/(-p*p+aa(b.derivative(),x)*p+g[1])))
            for col,N in nums.items():
                val=acb(0)
                for p,scale in pts:
                    y=strip(D,p,4)
                    assert y[0].contains(0) and y[1].contains(0)
                    val+=scale*(N.derivative()(p)-N(p)*(y[3]/y[2]+aa(G.derivative(),p)/(2*aa(G,p))))/y[2]
                n,q=tab[m][col]
                z=acb(n(e)/q(e))
                assert val.overlaps(z),(m,col,z.str(10),val.str(10))
                worst=worst.max(abs(val-z)/(1+abs(z)))
    return worst
def check(split=True):
    ctx.prec=480;tab=table();W=Full(sample());K=load()
    saved={}
    for e in (Q(1,1000),Q(3,8),Q(9,10)):
        err=vcheck(e,W,tab,K)
        log('54 weights',e,err.str(10))
        saved[str(e)]=err.upper().str(10)
    if not split:return
    out={}
    for i in range(3):
        c,G,h,d,V=curves(W,i)
        m,r,l=param(W,i,2)
        d3=(r[1]-s*l[1])**2-4*r[2]*(r[0]-s*l[0])
        cols={}
        T=tab[m];w=(P(),P([1]))
        for col,q in su3().items():w=add(w,(q*T[col][0],T[col][1]))
        for col,u in list(T.items())+[('SU3',w)]:
            even,odd=project(u,r,l)
            for e in (Q(1,3),Q(2,7)):
                x=r(e)/l(e)
                fp=r.derivative()(e)-x*l[1]
                assert u[0](e)/u[1](e)*l(e)/fp==even[0](x)/even[1](x)+odd[0](x)/odd[1](x)/fp
            a=pack(*odd,d*d3)
            assert all(map(Q,a['compact'])) and Q(a['infinity'])
            cols[col]=dict(degrees=[p.degree() for p in (*even,*odd)],finite_pairs=a['finite_pole_pairs'],
                        compact=a['compact'],infinity=a['infinity'])
        log('genus two',m,[r['finite_pairs'] for r in cols.values()])
        out[m]=cols
    return dict(check=saved,projections=out)
if __name__=='__main__':
    (root/'results/v8split.json').write_text(json.dumps(check(),indent=1)+'\n')
