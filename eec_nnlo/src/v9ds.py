"""Exact 345 spin projection from CDR and joint soft/collinear weights in D5."""
from collections import defaultdict,Counter
from math import prod
import json
from functools import lru_cache
import v7ds,v6ds
from v8ds import F,q,a,x,X,b,y,Y,c,u,z,Z,one,zero,v

def triple():
    rows=defaultdict(q.new)
    for ds,j,l,w in q.blocks():rows[ds]+=(l+1)*4**j*w
    wt=(0,0,0,0,0,0,0,1,1,1)
    def low(P):
        td=P.to_dict()
        W={e:sum(int(k)*l for k,l in zip(e,wt)) for e in td}
        m=min(W.values())
        return m,q.ctx(5).from_dict({e:n for e,n in td.items() if W[e]==m}),q.ctx(5).from_dict({e:n for e,n in td.items() if W[e]==m+1})
    @lru_cache(None)
    def ml(i):return low(q.mass(i))
    sums=Counter();terms=[]
    for ds,R in rows.items():
        if not R:continue
        order=sum(ml(i)[0] for i in ds)
        m,l,n=low(R)
        assert m-order>=-3
        if m-order<=-2:
            terms.append((ds,l,n) if m-order==-3 else (ds,zero,l))
            sums|=Counter(ds)
    n0=n1=zero
    for ds,l,n in terms:
        for i in (sums-Counter(ds)).elements():
            _,A0,A1=ml(i)
            l,n=l*A0,n*A0+l*A1
        n0+=l;n1+=n
    d=prod(ml(i)[1] for i in sums.elements())*1024

    def sub(p):return p.compose(a,b*y,b*Y,b,y,Y,one,u,z,Z)

    assert sub(n0)==sub(n0.derivative(1))==sub(n0.derivative(2))==0
    # The d^(-3) coefficient and its normal gradient vanish. The mean of
    # its quadratic jet is obtained using the transverse two-point tensor.
    N=sub(n1)+a*b*(y*z*sub(n0.derivative(1).derivative(1))
                  +Y*Z*sub(n0.derivative(2).derivative(2))
                  +(y*Z+Y*z-u)*sub(n0.derivative(2).derivative(1)))
    T=F(N,sub(d)).simplify()
    C0=Y+y+one
    target=F(C0*C0*(one+b*b)+2*a*(a+(one+b)*C0),8*b*C0*C0)
    def proj(i,j,k):
        E=v.antenna('E40i',dict(s13=F(i),s14=F(j),s34=F(u),s15=F(k),s35=F(z),s45=F(Z))).simplify()
        return F(sub(low(E.n)[1]),sub(low(E.d)[1]))
    L=proj(x,X,b);K=proj(y,Y,c)
    def swap(f):
        t=(a,X,x,b,Y,y,c,u,Z,z)
        return F(f.n.compose(*t),f.d.compose(*t))
    res=(T-target*(L+K+swap(L+K))/2).simplify()

    assert not res.n
    assert (T-target*(L+K)).n
    return dict(groups=len(terms),terms=[len(n0),len(n1),len(d)],projected=[len(T.n),len(T.d)],sym_error=0,unsym_not_zero=True)

def mapped():
    # Hard invariants a,b,c and daughter light-cone fraction r.
    f=v6ds.a40(*map(F,(a,x,X,y,Y,u)))
    r=z
    sub=lambda p:p.compose(a,b*r,b*(1-r),b,c*r,c*(1-r),c,zero,z,Z)
    diff=lambda p:p.derivative(4)-p.derivative(5)
    assert sub(f.n)==sub(diff(f.n))==0
    num=b*sub(f.n.derivative(7))+a*c*r*(1-r)*sub(diff(diff(f.n)))
    den=b*sub(f.d/u**2)
    P=F(2*r,1-r)+F(2*(1-r),r)+2*r*(1-r)
    T=F(b*b+c*c+2*a*(a+b+c),b*c)
    assert not (F(num,den)-P*T).n
    H=v6ds.H
    import sympy as s
    w=s.symbols('w')
    pole=v.W(1,1)
    L,R=H(w),H(1-w)
    sd=v.triple('sd30y5map',L,R,pole)+v.triple('sd30y5map',R,L,pole)
    assert sd.k==-1 and s.cancel(sd.c-2*w/(1-w)-2*(1-w)/w-2*w*(1-w))==0
    return dict(A40_error=0,sd_pair_error=0)

def powers():
    rr=defaultdict(q.new)
    for ds,j,l,w in q.blocks():rr[ds]+=(l+1)*4**j*w
    E=v.antenna('E40i',dict(s13=F(x),s14=F(X),s34=F(u),s15=F(b),s35=F(z),s45=F(Z))).simplify()
    D=v.antenna('B40i',dict(s13=F(x),s14=F(X),s34=F(u),s12=F(b),s23=F(z),s24=F(Z))).simplify()
    def low(f,wt):
        return min(sum(int(k)*l for k,l in zip(e,wt)) for e in f.monoms())
    @lru_cache(None)
    def mass(i,wt):return low(q.mass(i),wt)
    def vals(wt):
        hard=tuple(wt[i] for i in (0,4,5,6,1,2,3,7,8,9))
        out=[min(low(R,wt)-sum(mass(i,wt) for i in ds) for ds,R in rr.items() if R)]
        return out+[low(L.n,w)-low(L.d,w) for w in (wt,hard) for L in [E,D]]
    add=lambda *ww:tuple(map(sum,zip(*ww)))
    answer=[]
    for leg in [3,4]:
        def swap(w):
            return tuple(w[j] for j in (0,2,1,3,5,4,6,7,9,8)) if leg==4 else w
        A=(0,0,0,0,1,1,0,1,0,0)
        E0=swap((0,1,0,0,1,1,0,1,1,0))
        U=swap((0,1,0,0,1,0,0,1,1,0))
        H=(0,1,1,1,0,0,0,1,1,1)
        Es=swap((0,2,1,1,1,1,0,2,2,1))
        Ed=swap((0,1,1,0,1,1,0,2,2,1))
        extra=[vals(k) for k in (A,E0,U,H)]
        base=[v7ds.weights,(v.weights,*v7ds.weights[1:])]
        for group in base:
            for ww in [(*group,A,E0,U),(*group,E0,U,Es),(*group,H,U,Es)]:
                tot=add(*ww)
                for ds in rr:
                    for d in ds:assert mass(d,tot)==sum(mass(d,k) for k in ww)
        for ww in [(v.weights,*v7ds.weights[1:],E0,U,Ed)]:
            for ds in rr:
                for d in ds:assert mass(d,add(*ww))==sum(mass(d,k) for k in ww)
        answer.append(dict(leg=leg,orders=extra))
    return answer

def center():
    """Rational normalization for the critical disk in section 8."""
    from fractions import Fraction as Q
    from v6ds import linear
    x=Q(37,100)
    c=Q(1,50)
    lam=c/500
    b=8*lam
    A=1+lam
    B=c*A
    S=A+B+b
    W=sum(u/S*(1-u*S/((u+v)*(u+w))) for u,v,w in [(A,B,b),(B,A,b),(b,A,B)])
    return str(b/(4*A)*S**2*(x*x+(1-x)**2)*linear(A,B,b,lam/A)*W)

def run():
    return dict(triple=triple(),mapped=mapped(),powers=powers(),critical_center=center())
if __name__=='__main__':
    r=run()
    (v.ROOT/'results/v9ds.json').write_text(json.dumps(r,indent=2)+'\n')
    print(r)
