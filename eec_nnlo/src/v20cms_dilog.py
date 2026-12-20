"""Finite algebraic-logarithm-dilogarithm contraction of the complete gluon.
No numerical quadrature is used in the analytic path.
"""
from v20cms_exact import *
from mpmath import mp
from collections import Counter,defaultdict
def m(q):
    if isinstance(q,Q):return mp.mpf(int(q.numerator))/int(q.denominator)
    return mp.mpf(q)
def eps():return mp.power(10,-int(mp.dps*.45))
def near(x,y=0):return abs(x-y)<eps()*max(1,abs(x),abs(y))
def roots(a,b,c):
    if near(c):
        if near(b):return []
        return [-a/b]
    q=mp.sqrt(b*b-4*a*c)
    return [(-b+q)/(2*c),(-b-q)/(2*c)]
def val(p,z):
    out=0
    for a in reversed(p.coeffs()):out=out*z+m(a)
    return out
def poles(p):
    for f,n in p.factor()[1]:
        assert f.degree()<=2,(f.degree(),p)
        for t in roots(*[m(f[i])for i in range(3)]):yield t,n
def log1(a):
    if not mp.im(a):return mp.log(abs(1-1/mp.re(a)))
    return mp.log(1-1/a)
def pure(b,k):
    if near(b):return mp.zero if k==1 else mp.mpf(1)/(1-k)
    if k==1:return log1(b)
    return ((1-b)**(1-k)-(-b)**(1-k))/(1-k)
def moment(j,a):
    c=0 if near(a,1)else (a**(j+1)-1)*log1(a)
    return -(c+mp.fsum(a**q/(j+1-q)for q in range(j+1)))/(j+1)
_fast=False
@lru_cache(2048)
def acb_li2(dps,z):
    from flint import acb
    r=acb(mp.nstr(mp.re(z),dps+3),mp.nstr(mp.im(z),dps+3)).polylog(2)
    return mp.mpc(r.real.mid().str(dps+2,radius=False),r.imag.mid().str(dps+2,radius=False))
def li2(z):
    r=acb_li2(mp.dps,z) if _fast else mp.polylog(2,z)
    return mp.re(r)if not mp.im(z)else r
def kernel(a,b,j):
    assert not mp.im(a)and (mp.re(a)<0 or mp.re(a)>=1-eps())
    if j==1:
        if near(b):return -li2(1/a)
        if near(a,b):return log1(a)**2/2
        if near(a,1):return -li2(a/(a-b))
        return log1(a)*log1((a-b)/(a-1))+li2((a-1)/(a-b))-li2(a/(a-b))
    n=j-1
    if near(a,b):return (pure(a,n+1)-(1-a)**(-n)*pure(a,1))/n
    v=0 if near(a,1)else ((a-b)**(-n)-(1-b)**(-n))*log1(a)
    return (v-mp.fsum((a-b)**(k-n-1)*pure(b,k)for k in range(1,n+1)))/n
def rational(r,poly_moment,pole_moment,track=None):
    # All denominator factors for this graph family have degree <= 2.
    q,t=divmod(r.n,r.d)
    z=[m(a)*poly_moment(j)for j,a in enumerate(q.coeffs())if a]
    for b,k in poles(r.d):
        if k==1:
            co=val(t,b)/val(r.d.derivative(),b)
            z.append(co*pole_moment(b,1))
            if track is not None and near(b):track[1]+=co
        else:
            assert near(b)
            d=Div(r.d,X**k)
            u=[]
            for j in range(k):
                h=(m(t[j])-sum(m(d[j-a])*u[a]for a in range(j)))/m(d[0])
                u.append(h)
                z.append(h*pole_moment(b,k-j))
                if track is not None:track[k-j]+=h
    return mp.fsum(z)
def weighted(r,logs):
    return rational(r,lambda k:mp.fsum(t*moment(k,a)for t,a in logs),
        lambda b,j:mp.fsum(t*kernel(a,b,j)for t,a in logs))
def massless(r,L,track):
    d=defaultdict(lambda:mp.zero)
    v=rational(r,lambda k:mp.one/(k+1),pure,d)
    for j,z in d.items():track[j]+=z*L
    return v*L
def logs_linear(p):
    if p.degree()==0:return []
    assert p.degree()==1
    return [(mp.one,-m(p[0])/m(p[1]))]
def massive(C,i,j,r,a,b,D,Q0):
    q0=mp.sqrt(m(Q0[0]));q1=m(Q0[1]);q2=m(Q0[2])
    w=q1/(2*q0);g=mp.sqrt(q0*q0+q1+q2)-q0-w
    if near(g):
        q=Q0[0].sqrt();W=Poly([q,Q0[1]/(2*q)])
        assert W*W==Q0 and W(1)>0
        L=[(mp.mpf(n),t)for t,n in poles(D+X*W)]
        L+=[(-mp.mpf(n)/2,t)for d in (C.d[i],C.d[j])for t,n in poles(d)]
        return weighted(r/(X*W),L)
    k=-2*q0*g
    B0=w*w-q2;B1=2*w*g;B2=g*g
    B=lambda t:B0+B1*t+B2*t*t
    L=[]
    for z in (i,j):
        M,n=C.m[z]
        for sign in (1,-1):
            c=m(M[0]);d=m(M[1])+sign*mp.sqrt(m(norm(n)))
            for t in roots(c*B0,c*B1+d*k,c*B2):
                assert near(mp.im(t))
                t=mp.re(t)
                if near(t,1):t=mp.one
                V=k*t;W=B(t)
                h=m(D[0])*W*W+m(D[1])*V*W+m(D[2])*V*V
                q=V*(q0*W+(w+g*t)*V)
                assert near(h*h,q*q)
                assert not near(q)
                L.append((mp.mpf('.5')if near(h,-q)else mp.mpf('-.5'),t))
    assert len(L)==8
    def pole(b,j):
        return mp.fsum(c*kernel(a,b,j)for c,a in L)
    terms=[m(r(Q(0)))*pole(mp.zero,1)]
    # Polynomial part after division by the true x denominator.
    q,t=divmod(r.n,r.d)
    U,V=roots(B0,B1,B2)
    for l,e in enumerate(q.coeffs()):
        if not l or not e:continue
        for b,c in [(U,V),(V,U)]:
            for j in range(1,l+1):
                h=l-j
                v=mp.fsum(mp.binomial(l-1,s)*b**(l-1-s)*(-1)**(h-s)*mp.binomial(l+h-s-1,h-s)
                        *(b-c)**(-l-h+s)for s in range(h+1))
                terms.append(m(e)*(k/B2)**l*v*pole(b,j))
    for u,n in poles(r.d):
        assert n==1 and not near(u)
        v=val(t,u)/val(r.d.derivative(),u)
        h0,h1,h2=-u*B0,k-u*B1,-u*B2
        points=roots(h0,h1,h2)
        if near(points[0],points[1]):
            terms.append(v*k/u/h2*pole(points[0],2))
        else:
            for b in points:terms.append(v*k/u/(h1+2*b*h2)*pole(b,1))
    return mp.fsum(terms)/q0
def read():
    obj=json.loads((ROOT/'results/v20cms_exact.json').read_text(encoding='utf8'))
    C=Angular(point())
    assert obj['momenta']==[[str(q)for q in p]for p in C.p]
    coeff=obj['coefficients']
    def decode(row):return R(*[Poly(list(map(Q,p)))for p in row])
    C.constant=decode(coeff['regular'])
    C.singles={i:decode(p)for i,p in enumerate(coeff['single'])}
    C.pairs={(i,j):(decode(p),None,None)for i,j,p in coeff['pair']}
    return C
def contract(C,dps=52,fast=False):
    global _fast
    _fast=fast
    if fast:ctx.dps=dps+18
    mp.dps=dps
    dec=defaultdict(list)
    t0=time.perf_counter();cancel=defaultdict(lambda:mp.zero)
    dec['regular'].append(massless(C.constant,1,cancel))
    dec['soft'].append(massless(R(A**3*C.G*C.W,8*X),mp.log(m(C.cross)),cancel))
    for i,r in C.singles.items():
        if C.null[i]:continue
        a,v=C.m[i];t=mp.sqrt(m(norm(v)))
        L=[(sign*mp.one,-m(a[0])/(m(a[1])+sign*t))for sign in (1,-1)if not near(m(a[1])+sign*t)]
        dec['single'].append(weighted(r/X,L)/(2*t))
    for (i,j),(r,_,_)in C.pairs.items():
        a,u=C.m[i];b,v=C.m[j];D=C.D(i,j)
        if C.null[i]and C.null[j]:
            ell=mp.log(m(D[2]/(2*a[1]*b[1])))
            dec['two_null'].append(massless(r/D,ell,cancel))
        elif C.null[i]or C.null[j]:
            z=j if C.null[i]else i
            L=logs_linear(Div(D,X))+[(-mp.mpf(n)/2,t)for t,n in poles(C.d[z])]
            dec['one_null'].append(weighted(r/D,L))
        else:
            delta=Div(D**2-C.d[i]*C.d[j],X**2)
            assert delta.degree()<=2
            dec['both_massive'].append(massive(C,i,j,r,a,b,D,delta))
    vals={k:mp.fsum(v)for k,v in dec.items()}
    ans=mp.fsum(vals.values());d={k:mp.nstr(v,dps-12)for k,v in vals.items()}
    assert abs(mp.im(ans))<eps()and all(abs(t)<eps()for t in cancel.values()),(ans,cancel)
    _fast=False
    return dict(dps=dps,terms={k:len(v)for k,v in dec.items()},components=d,total=mp.nstr(mp.re(ans),dps-12),
                soft_residue={k:mp.nstr(v,6)for k,v in cancel.items()},seconds=time.perf_counter()-t0)
if __name__=='__main__':
    from v20cms import guard,save
    guard();case=read();rows=[]
    for dps in [48,72]:
        row=contract(case,dps);rows.append(row);save('_dilog',rows)
        print(row,flush=True)
