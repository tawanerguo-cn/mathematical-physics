"""One common angular series for every unresolved cut, see derivations/v4global.md.
The mathematical value is defined by nested limits. Finite prefixes are diagnostics.
No fallback zero is substituted for an uncomputed physical contribution.
"""
from v4loop import *
import v4interp as ip
import cdr_project5 as rr
import v4b_tree as born
from v4moments import files
from v4continue import A,arb,mask,dim,ctx as prec,extract
from flint import fmpq_poly as Poly
def fresh(g,J,L,h):
    D=2+2*h
    out=defaultdict(lambda:defaultdict(F))
    def add(c,r):
        for k,v in r.items():out[c][k]+=v
    if g=='RR':
        for src in 'giqs':
            for c,d in rr.samples(src,h,J).items():add(c,d['rows'])
    elif g=='UV':
        op=Projection(D,4)
        for c,p in zip(colors,born.uv(born.poly(D,J))):add(c,op.sum(fold(p)))
    elif g=='RV':
        op=Projection(D,4)
        for f in files.values():
            for c,p in reduced(load(f),D,J,L).items():add(c,op.sum(fold(p)))
    else:raise KeyError(g)
    return out
def grid(g,J,L):
    h=Poly([0,1])
    if g=='RV':
        M=5+6*(J-1)+L-1
        den=ip.den(h,M)
        return den,den.degree()-1+7+L
    M=(3+4*(J-1)) if g=='UV' else (4+6*(J-1))
    d=prod((2*h+1+2*j for j in range(M//2)),start=Poly([1]))
    d*=prod(((5 if g=='UV' else 6)*h+2+j for j in range(2*M)))
    if g=='RR':d*=prod(3*h+j for j in range(M))
    return d,d.degree()+4
def tables(g,J=1,L=2,reuse=True):
    if min(J,L)<1:raise ValueError()
    if g not in ('RR','RV','UV'):raise KeyError(g)
    if reuse and g=='RR' and J==1:
        for src in 'giqs':
            u=rr.load(src)
            for col,comp in u['components'].items():yield col,ip.dec(u['denominator']),comp['rows']
    elif reuse and g=='RV' and J==1 and L==2:
        for src in 'qgs':
            u=load('v4interp_'+src+'2.json')
            for col,rows in u['rows'].items():yield col,ip.dec(u['denominator']),rows
    else:
        d,k=grid(g,J,L)
        xs=list(map(F,range(1,k+2)))+[F(13,9)]
        ys=[fresh(g,J,L,h) for h in xs]
        for col in colors:
            ys1=[y.get(col,{}) for y in ys]
            rows=[]
            for key in sorted(set().union(*ys1)):
                v=[y.get(key,F(0))*d(x) for x,y in zip(xs,ys1)]
                p=ip.interpolate(xs[:-1],v[:-1])
                assert p(xs[-1])==v[-1]
                if p:rows.append([*key,ip.enc(p)])
            if rows:yield col,d,rows
def horner(p,t):
    v=A([0])
    for c in reversed(p.coeffs()):v=v*t+arb(c)
    return v
def beta(a,b):
    return (a.lgamma()+b.lgamma()-(a+b).lgamma()).exp()
def jets(g,z,N,J=1,L=2,K=80,reuse=True):
    """Arb jets through N in disk variable. K is the length of the Gauss power series.
    The returned balls cover arithmetic rounding only. K,J,L and N need their limits.
    """
    prec.cap=N+1
    w=A([0,1]);h=dim(w);Z=arb(z)
    if not 0<Z<1:raise ValueError('0 < z < 1')
    u=2*h+1;n=5 if g=='RR' else 4;t=(n-3)*h
    factor=mask(g,w)*((h-1)*(Z*(1-Z)).log()).exp()/beta(h,h)*beta(u,t)*beta(u,u+t)/2
    if g=='RR':factor*=beta(2*h,h)
    @lru_cache(None)
    def hyper(i,j):
        a=u+i;c=2*u+t+j
        k=A([1]);v=k
        for m in range(1,K):
            k=k*Z*(a+m-1)**2/((c+m-1)*m)
            v+=k
        return v
    b=defaultdict(lambda:A([0]))
    for col,d,rows in tables(g,J,L,reuse):
        z0=A([0])
        for e,i,j,p in rows:z0+=Z**e*horner(ip.dec(p),h)*hyper(i,j)
        b[col]+=factor*z0/horner(d,h)
    return b
def restore(g,b,N):
    """Formal Laurent coefficients through finite at fixed N (not physical poles)."""
    ord={'RR':8,'RV':9,'UV':5}[g]
    prec.cap=ord+2;e=A([0,1]);h=1-e
    n=5 if g=='RR' else 4
    mult=((e*arb.const_euler()+h.lgamma()-(2*h).lgamma())*(n-2)).exp()/h
    if g=='RV':mult*=((1+e).lgamma()+e*arb.const_euler()).exp()*e.cos_pi()
    if g=='UV':mult/=1   # -beta0 is already included in the kernel
    shift=ord+int(g!='RR')
    out={}
    for c,x in b.items():
        q=A(extract(g,x,N,1))*mult
        out[c]={i-shift:q[i] for i in range(shift+1)}
    return out
def start():
    prec.prec=512
    out=dict(status='Joint regulated test ONLY. w=0 is h=5. K=100 and K=160 are Gauss-series truncations, N=3. No physical finite part.',
             z='1/2',J=1,L=2,N=3,groups={})
    for g in ('UV','RR','RV'):
        print('starting',g,flush=True)
        a,b=[jets(g,'0.5',3,K=k) for k in (100,160)]
        t=restore(g,b,3)
        raw=fresh(g,1,2,F(5))
        op=Projection(12,5 if g=='RR' else 4)
        P=mask(g,A([0]))[0]
        sub={}
        for c,v in b.items():
            with mp.workdps(60):
                target=op.value(raw[c],'.5')
                value=mp.mpf((v[0]/P).mid().str(55,radius=False))
                delta=abs(value-target)/(1+abs(target))
                assert delta<mp.mpf('1.e-34'),(g,c,delta)
            sub[c]=dict(angular_at_h5=mp.nstr(target,42),unmasked_delta=float(delta),
                taylor=[v[i].str(40) for i in range(4)],K_change=[(v[i]-a[c][i]).str(6) for i in range(4)])
            assert all(y.is_finite() for y in t[c].values())
        print(g,list(sub),time.time(),flush=True)
        out['groups'][g]=sub
        (ROOT/'results/v4analytic_start.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':start()
