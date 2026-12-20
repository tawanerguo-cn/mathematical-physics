"""Exact conditional elimination of two coordinates in the RR tree."""
from v7az import *
def interior(c=Q(999,1000),z=Q(3,5)):
    a=[1,3,4];b=[4,2,3]
    A=dot(a,a);B=dot(b,b)
    r=[Q(i*i,A) for i in a];q=[Q(i*i,B) for i in b]
    h=[r[i]*q[j]+r[j]*q[i]-2*c*Q(a[i]*b[i]*a[j]*b[j],A*B) for i,j in combinations(range(3),2)]
    T=sum(h);assert T<z
    return z,T*(1-z)/(z*(1-T)),r,q,[x/T for x in h]
def partition(shape):
    # Collision test for every possible mass denominator before numerator cancellation
    used=set()
    for g in range(3):
        A,s,m,w=make(shape,(0,1),g)
        fs={str(f):f for b in masses(s).values() for f,n in b.factor()[1]}.values()
        n=0;gap=mp.inf
        for f in fs:
            if f.degrees()[1] or not f.degrees()[0] or str(f) in used:continue
            used.add(str(f))
            for d in fs:
                if not d.degrees()[1]:continue
                for u,j in to1(f.resultant(d,'v'),1).factor()[1]:
                    for t in roots(key(u)):
                        ratio=abs(t-real(m))/mp.sqrt(real(w))
                        n+=int(ratio<=1)
                        gap=min(gap,ratio)
        print(g,n,mp.nstr(gap,8))
if __name__=='__main__' and len(sys.argv)==1:
    mp.dps=55
    for j in (100,1000,10000,100000,1000000):
        print(j)
        partition(interior(1-Q(1,j)))
def affine_average(a,b,mid,width2,e):
    """Normalized B(-e,-e) moment, exact Q CRT then real Gauss 2F1."""
    cr=defaultdict(P);addfrac(cr,{0:a},b)
    p,ls=poleparts(cr,Q(0),False)
    h=-real(e);z=real(mid);w=mp.sqrt(real(width2))
    assert h>0
    ans=mp.fsum(real(d)*mp.binomial(k,2*j)*z**(k-2*j)*w**(2*j)*mp.rf(mp.mpf('.5'),j)/mp.rf(h+mp.mpf('.5'),j) for k,d in enumerate(p.coeffs()) for j in range(1+k//2))
    for (r,j),d in ls.items():
        if abs(r-z)<=w:raise ArithmeticError('crossing in conditional azimuth; need a joint prescription')
        # start on the more distant edge
        k=mp.sign(r-z)
        ans+=d*(z-k*w-r)**(-j)*mp.hyp2f1(j,h,2*h,2*k*w/(r-z+k*w))
    return ans
def mine(pair=(0,2),e=Q(-1,2),src='RRq',shape=None):
    if shape is None:shape=interior()
    blocks,A=audit(src,pair,e,shape)
    @lru_cache(None)
    def basis(f,j,k):
        if e==Q(-1,2):
            y=defaultdict(P)
            addfrac(y,{0:U*v**k},A.H*(P(list(f))**j if j else one))
            return fred(y,A.H,Q(0))
        return fred({(f,j,0):v**k},A.H,e)
    @lru_cache(None)
    def independent(f,j,k):
        return mp.quad(lambda u:(u*(1-u)/mpval(A.H,u))**(-2*real(e))*u**k/
            (mpval(P(list(f)),u)**j if j else 1),[0,.5,1])
    res=[]
    n=20
    if e==Q(-1,2):
        nodes=[mp.cospi(mp.mpf(i*2+1)/(2*n)) for i in range(n)]
        weights=[mp.mpf(1)/n]*n
    else:
        nodes,weights=mp.gauss_quadrature(n,'jacobi',-1-real(e),-1-real(e))
        weights=[w/mp.fsum(weights) for w in weights]
    for g,c,y,m,w in blocks:
        x=[real(m)+mp.sqrt(real(w))*t for t in nodes]
        a=mp.fsum(affine_average(u,d,m,w,e)*basis(*k) for k,(u,d) in y.items())
        b=mp.fsum(independent(*k)*mp.fsum(q*mpval(u,t)/mpval(d,t) for t,q in zip(x,weights)) for k,(u,d) in y.items())
        err=abs(a-b)/(1+abs(b))
        print(g,c,mp.nstr(a,12),mp.nstr(err,4),flush=True)
        assert err<mp.mpf('1e-27')
        res.append({'group':g,'color':c,'terms':len(y),'value':mp.nstr(a,38),'scaled_delta':mp.nstr(err,5)})
    return {'eps':str(e),'src':src,'pair':pair,'shape':str(shape),'groups':res,'warning':'different groups evaluated at distinct outer conditions, do not add'}
if __name__=='__main__' and len(sys.argv)>1:
    mp.dps=66
    rows=[mine(src=s) for s in sys.argv[1:]]
    rows.append(mine(e=Q(-1,3)))
    (root/'results/v7twice.json').write_text(json.dumps(rows,indent=1)+'\n')
