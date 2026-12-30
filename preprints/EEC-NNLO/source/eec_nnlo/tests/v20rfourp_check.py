"""Independent direct Euler and sphere quadrature, plus LP end-to-end regression."""
from v20rfguard import guard
from v20rfourp_sum import *
from mpmath import mp
from collections import Counter
def shapes():
    U=Counter();V=Counter();N=0
    with gzip.open(srcfile,'rt',encoding='utf8')as file:
        for l in file:
            i,c,j,counts,m,rows=json.loads(l)
            for (p,x,y,v,f,q,g,nu,e,A),a,c0 in rows:
                U[i,tuple(nu),e,A,g]+=1;V[j,f,q,g]+=1
                N+=1
    return U,V,N
def rat(x,b0):
    def poly(t):
        return mp.polyval([mp.mpf(str(a))for a in t.coeffs()[::-1]],b0)if t else 0
    return poly(x.u)/poly(x.v)
def product(p,v):
    return mp.fprod(x**n for x,n in zip(v,p))
def relative(v,t):
    return abs(v-t)/max(1,abs(v),abs(t))
def triangle_test(U,gl,t,u):
    b0=mp.mpf(3)/5
    r=t*(1-u)/(1-t*u)
    C=(t,1-t,u,1-u,1-t*u)
    unit=[((1+w)/2,a/2)for w,a in gl]
    nodes=[(w**5,5*w**4*a)for w,a in unit]
    H=lambda z:mp.hyp2f1(1,b0,1+2*b0,1-z)
    table=[(z,a*(1-t*z)**b0,H(r*z))for z,a in nodes]
    basis=[1,(1-t)**b0,(1-t)**b0*H(r),
           -b0*t*mp.fsum(a*h/(1-t*z)for z,a,h in table),
           -b0*r*mp.fsum(a*h/(1-r*z)for z,a,h in table),
           -b0*r*mp.fsum(a/(1-r*z)for z,a,h in table)]
    normal=mp.gamma(1-b0)*mp.gamma(1+b0)**2/mp.gamma(1+2*b0)
    lines=[]
    for i,nu,eta,A,g in sorted(U):
        a,l,k=nu
        if i==1:
            V=2+l+k-A+b0; W=1+a-A+b0
            fun=lambda z:z**l*(1-z)**k*mp.hyp2f1(1+eta,V,V+W,1-r*z)
        else:
            V=2+a+l-A-(1+eta)+b0; W=1+k-A+b0
            fun=lambda z:z**l*(1-z)**a*(1-r*z)**(-1-eta)
        expected=mp.gamma(A-b0)*mp.beta(V,W)*mp.fsum(w*(1-t*z)**(b0-A)*fun(z)for z,w in nodes)
        h,G,L=triangle(i,nu,eta,A,g)
        got=normal*rat(h,b0)*mp.fsum(product(p,C)*rat(y,b0)*basis[u0]for (p,u0),y in L.items())
        err=relative(got,expected)
        if err>mp.mpf('1e-31'):print('triangle',i,nu,eta,A,g,mp.nstr(err),mp.nstr(got),mp.nstr(expected))
        lines.append(err)
    return max(lines)
def angular_test(V,gl,u,w):
    b0=mp.mpf(3)/2
    m=u+w-2*u*w
    delta=2*mp.sqrt(u*(1-u)*w*(1-w))
    norm0=mp.beta(mp.mpf(1)/2,b0+mp.mpf(1)/2)
    co=(u,w,u-w,1-u-w)
    rows=[(m+h*delta,1-h*h,c/norm0)for h,c in gl]
    @lru_cache(None)
    def mean(j,f,q,g):
        a=f-3*b0*(j==2);c=q-3*b0*(j==1)
        return mp.fsum(y*d**(1-g)*z**a*(1-z)**c for z,d,y in rows)
    lines=[]
    for j,f,q,g in sorted(V):
        basis=[mean(j,0,0,0),(u-w)*mean(j,-1,0,0),(1-u-w)*mean(j,0,-1,0)]
        got=mp.fsum(product(k[:4],co)*rat(y,b0)*basis[k[-1]]for k,y in spherical(j,f,q,g).items())
        expected=mean(j,f,q,g)
        err=relative(got,expected)
        if err>mp.mpf('1e-31'):print('angular',j,f,q,g,mp.nstr(err),mp.nstr(got),mp.nstr(expected))
        lines.append(err)
    return max(lines)
def kernel_checks():
    U,V,N=shapes();mp.dps=77
    X,W=mp.gauss_quadrature(97,'legendre');gl=list(zip(X,W))
    out=dict(input_records=N,triangle_shapes=len(U),angular_shapes=len(V),precision=mp.dps,nodes=len(gl))
    for key,t,u in [('a','0.47','0.35'),('b','0.31','0.64')]:
        r=triangle_test(U,gl,mp.mpf(t),mp.mpf(u))
        print('triangle',t,u,mp.nstr(r,9),flush=True)
        assert r<mp.mpf('1e-31')
        out['triangle_'+key]=dict(t=t,u=u,b='3/5',max_scaled_error=mp.nstr(r,16))
    for key,u,w in [('a','0.005','0.4'),('b','0.995','0.4')]:
        r=angular_test(V,gl,mp.mpf(u),mp.mpf(w))
        print('angular',u,w,mp.nstr(r,9),flush=True)
        assert r<mp.mpf('1e-31')
        out['angular_'+key]=dict(u=u,w=w,b='3/2',max_scaled_error=mp.nstr(r,16))
    return out
def oldcase():
    import v20jpent_full as lp
    import v20jric_extra as old1
    import v20jpent_cross as old2
    c='FFF';E=(3,7)
    oldfiles=['v20jric_FFF_3_7_cut1.json','v20jpent_FFF_3_7_cut2all.json']
    check=[]
    for i in (1,2):
        old=(old1 if i==1 else old2)
        raw0=old.records(c,E)
        source=lambda c,i,det:lp.fullterms(c,E,i,det)
        D,counts=records(c,i,provider=source)
        assert raw0.keys()==D.keys()and all(not (raw0[k]-u)for k,u in D.items())
        T=[]
        for j in range(3):
            engine=Fast(j)
            X=weights(i,j,{k[1:]:v for k,v in D.items()if k[0]==j})
            with contextlib.redirect_stdout(io.StringIO()):
                U=first(engine,X)
                U=grouped(1,engine,U,False)
                U=grouped(2,engine,U,False)
            rows=[[a,g,list(map(str,v.coeffs()))]for (p,a,g),v in U.items()if v.length()]
            T.append(contract(j,rows))
            engine.clear()
        val=merge(T)
        path=results/oldfiles[i-1]
        expected=json.loads(path.read_text(encoding='utf8'))
        assert all(not s.expand(x-s.sympify(expected[str(k)]))for k,x in val.items()),(i,val,expected)
        print('LP regression',i,'exact through b^0',flush=True)
        check.append(dict(reference=path.name,sha256=digest(path),records=len(D),powers=list(val),exact=True))
    return check
if __name__=='__main__':
    guard(900)
    out=kernel_checks()
    out['regression']=oldcase()
    out['input_sha256']=digest(srcfile)
    save(results/'v20rfourp_check.json',out)
