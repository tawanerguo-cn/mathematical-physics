"""Check the five-dimensional pushforward by explicit monomial primitives."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20rfp68_tri import *
from v20rfp68_check import evaluated,mon
from v20r00_pack import Ctx
from math import comb,factorial
from functools import lru_cache


@lru_cache(None)
def mult(a,j):
    b=p.b
    t=b*p.poch(a,-1)/(b+j+1-a)/p.R(Poly([2,3,1]))
    assert t.val()>=0
    return Poly((p.Series(t.u.coeffs(),prec=7)/p.Series(t.v.coeffs(),prec=7)).coeffs())


def both_derivatives(C,i,x,y,t,U,L,V,R):
    """Specialize energies first. Extract (-v.grad)^l from a scalar displacement."""
    m=1-x-y;c=1-t
    z=(x,y,m,t,c,x+y,1-x,1-y)
    zr=(y,x,m,c,t,x+y,1-y,1-x)
    @lru_cache(16000)
    def val(e):
        return mon(z,e),mon(zr,e)
    F=Ctx.get(('a0','a1','a2','a3','a4','bb'))
    Y=Ctx.get(('d','disp','bb'))
    d,e,b=Y.gens()
    arg=[U*i+y*e,U*(1-i)-y*e,Y.constant(L),V-d-x*e,d+x*e,b]
    for a,(lo,H)in C.items():
        assert not any(lo[8:])
        u,v=val(lo[:8])
        nums=defaultdict(Q)
        for k,q in H.terms():
            w=tuple(map(int,k))
            f,g=val(w[:8])
            nums[w[8:]]+=q*f*u
            nums[tuple(reversed(w[8:13]))+w[13:]]+=q*g*v
        S=F.from_dict(dict(nums)).compose(*arg,ctx=Y)
        by_order=defaultdict(dict)
        for (j,h,n),q in S.terms():
            h=int(h)
            q*=(-1 if i else 1)*y*factorial(h)/(x*y)**(1+h)
            by_order[h][int(j),int(n)]=q
        for h,U0 in by_order.items():yield a-1-h,Q(1),R.from_dict(U0)


def explicit(C,i,g,chart,side,both=False):
    f,w,v,s0,r=g[:5]
    A=1+f;B=1+w;H0=1+v
    x,y,m=[a/(A*H0)for a in ((v*f,v,A),(A,v,v*f),(v,A,v*f))[chart]]
    t=w/B;c=1/B;H=1+c*s0+t*r
    U=c*s0/H;L=1/H;V=t*r/H
    jac=v/(A**2*B**2*H0**3)*c*t/H**3
    P=U*(m*V if not i else (1-y)*V+x*t*L)
    slope=y*(U+c*L)
    base=P+side*slope*V
    R=Ctx.get(('d','beta'))
    d,b=R.gens()
    arg=[R.constant(k)for k in (x,y,m,t,c,x+y,1-x,1-y,U*i,U*(1-i),L)]+[V-d,d,b]
    def blocks():
        if both:
            yield from both_derivatives(C,i,x,y,t,U,L,V,R)
        else:
            for (k,a),(lo,Z)in C.items():
                if k!=i:continue
                assert not any(lo[8:])
                scale=mon([x,y,m,t,c,x+y,1-x,1-y],lo[:8])
                yield a,scale,Z.compose(*arg,ctx=R)
    ans=Poly()
    for a,scale,T in blocks():
        for (j,h),u in T.terms():
            j,h=int(j),int(h)
            v=scale*u*(2*side-1)*slope**(-j-1)
            u0=Poly([0]*h+[v])
            for l in range(j+1):
                z=comb(j,l)*(-P)**(j-l)*base**(l+1-a)
                ans+=u0*mult(a,l)*z
    return x**2*y**2*m*t*c*base,Poly([(ans*jac)[j]for j in range(7)])


def verify(c,n,i,one=False,faces=None):
    both=faces is not None
    if faces is None:faces=p.reduce0(N,p.parent(N,raw(c,n),n),i if one else None)
    C=faces if one or both else paired(faces,i)
    count=0
    for j in range(2):
        W,seq=plan(i,j)
        table=subfile(c,n,j,one,'gz',i)
        A=restore(table)if table.exists()else W.pack(C,i,j,False)
        for h in ((2,)if (c,n)==(1,0)else (2,6)):
            g=[Q(k+2*h+1,2*k+h+3)for k in range(12)]
            old=explicit(C,i,g,W.chart,j,both)
            new=evaluated(W.D,A,g)
            assert old==new,(c,n,i,j,old,new)
            count+=1
    status('rational primitives',c,n,i,count)
    return dict(column=c,n=n,pair=i,individual=one,points=count,from_pentagon=both)


if __name__=='__main__':
    checks=[]
    for t in [(0,-1,1,True),(0,-1,0,True),(2,0,1),(6,0,1),(1,-1,1)]:
        checks.append(verify(*t))
        gc.collect()
    save(results/'v20rfp68_moment_base.json',dict(checks=checks,through=6))
    C=p.parent(N,raw(1,0),0)
    p.angular.cache_clear();gc.collect()
    for i in (0,1):checks.append(verify(1,0,i,faces=C))
    save(results/'v20rfp68_moment.json',dict(checks=checks,through=6))
