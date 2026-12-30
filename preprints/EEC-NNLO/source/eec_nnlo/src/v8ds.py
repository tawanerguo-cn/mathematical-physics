"""Physical s34 collinear residue of the D5 subtraction, with four-dimensional spin trace."""
from collections import defaultdict,Counter
from fractions import Fraction
from math import prod
import json
import v5ds as v
from v5ds import q,a,x,X,b,y,Y,c,u,z,Z
import v6ds
from flint import fmpq
one=1+0*a
zero=a*0

class F:
    def __init__(self,n,d=1):
        if d==0:  # v5ds.antenna uses cls(1000,0) for initial zero
            assert n==1000
            n,d=0,1
        self.n=one*n
        self.d=one*d
    @staticmethod
    def make(k):
        if isinstance(k,F):return k
        if isinstance(k,Fraction):k=fmpq(k.numerator,k.denominator)
        return F(k)
    def __add__(self,k):
        k=F.make(k)
        if self.d==k.d:return F(self.n+k.n,k.d)
        g=self.d.gcd(k.d)
        return F(self.n*(k.d/g)+k.n*(self.d/g),self.d*(k.d/g))
    __radd__=__add__
    def __pos__(self):return self
    def __neg__(self):return F(-self.n,self.d)
    def __sub__(self,k):return self+(-k)
    def __rsub__(self,k):return k+(-self)
    def __mul__(self,k):
        k=F.make(k)
        return F(self.n*k.n,self.d*k.d)
    __rmul__=__mul__
    def __pow__(self,k):
        if k<0:return F(self.d**(-k),self.n**(-k))
        return F(self.n**k,self.d**k)
    def __truediv__(self,k):return self*F.make(k)**(-1)
    def __rtruediv__(self,k):return self**(-1)*k
    def simplify(self):
        g=self.n.gcd(self.d)
        return F(self.n/g,self.d/g)

r=x
s=one-r
A,B,H=X,Y,Z
P=r*r+s*s
def col(f):
    return f.compose(a,r*A,s*A,b,r*B,s*B,c,zero,r*H,s*H)
def moment(f):
    def d(f,i):return f.derivative(i)-f.derivative(i+1)
    def j(f,i):return s*f.derivative(i)+r*f.derivative(i+1)
    return H*col(f.derivative(7))+b*col(j(f,1))+c*col(j(f,4))+r*s*(
        A*b*col(d(d(f,1),1))+B*c*col(d(d(f,4),4))+(A*c+B*b-H*a)*col(d(d(f,1),4)))
def project(w,p):
    num,den=w.n,w.d/u**p
    if p==1:return F(col(num),col(den))
    assert col(num)==col(num.derivative(1)-num.derivative(2))==col(num.derivative(4)-num.derivative(5))==0
    return F(moment(num),H*col(den))
def rr():
    rows=defaultdict(q.new)
    for d,j,l,w in q.blocks():
        rows[d]+=(l+1)*4**j*w
    assert all(d.count(12)<=2 for d in rows)
    out=F(0)
    stats=[]
    for p in [1,2]:
        groups=[(d,R) for d,R in rows.items() if d.count(12)==p and R]
        D=Counter()
        for d,R in groups:D|=Counter(d)
        num=sum(R*prod(q.mass(i) for i in (D-Counter(d)).elements()) for d,R in groups)
        den=prod(q.mass(i) for i in D.elements())*1024
        stats.append([p,len(groups),len(num),len(den)])
        out+=project(F(num,den),p)
    return out.simplify(),stats
def weights(E,D):
    """Check simultaneous minima in lambda, c, rho, fraction and a soft daughter energy."""
    import v7ds
    from functools import lru_cache
    rows=defaultdict(q.new)
    for ds,j,l,w in q.blocks():rows[ds]+=(l+1)*4**j*w
    @lru_cache(None)
    def mass(i,t):
        return min(sum(k*l for k,l in zip(e,t)) for e in q.mass(i).monoms())
    def val(f,t):
        return min(sum(int(k)*l for k,l in zip(e,t)) for e in f.monoms())
    out=[]
    for i in (3,4):
        w1=(0,1,0,0,1,0,0,1,1,0) if i==3 else (0,0,1,0,0,1,0,1,0,1)
        w2=(0,2,1,1,1,1,0,2,2,1) if i==3 else (0,1,2,1,1,1,0,2,1,2)
        w3=(0,1,1,0,1,1,0,2,2,1) if i==3 else (0,1,1,0,1,1,0,2,1,2)
        for ww in [(*v7ds.weights,w2,w1),(v.weights,v7ds.weights[1],v7ds.weights[2],w2,w1),
                  (v.weights,v7ds.weights[1],v7ds.weights[2],w3,w1)]:
            total=tuple(map(sum,zip(*ww)))
            for ds in rows:
                for d in ds:assert mass(d,total)==sum(mass(d,k) for k in ww)
        rr=min(val(R,w1)-sum(mass(d,w1) for d in ds) for ds,R in rows.items() if R)
        vals=[rr]
        for L in (E,D):
            L=L.simplify()
            vals.append(val(L.n,w1)-val(L.d,w1))
        assert vals==[-1,-1,-1]
        out.append(dict(leg=i,orders=list(map(int,vals))))
    return out

def maps():
    """Direct algebraic limit of DAK2 on collinear daughters, including rho^2."""
    import sympy as sp
    def dak(U,V,W):
        r=V/(U+V)
        S=U+V+W
        return (1+4*r*(1-r)*U*V/S/W,(1+R+V*(1+R-2*r)/(U+W))/2,r,
                (1-R+U*(1-R-2*r)/(V+W))/2)
    def dak2(A,B,C,D,E,F):
        S=A+B+C+D+E+F
        r=(C+E)/(A+C+E)
        t=D/(B+D+E)
        g=((F*E-A*D-B*C)**2-4*A*B*C*D)
        rho2=1+(r-t)**2*g/(F*S)**2+((r*(1-t)+t*(1-r))*2*(A*D+B*C-F*E)
              +4*r*(1-r)*A*C+4*t*(1-t)*B*D)/(F*S)
        x=((1+R)*S-(2*C+E)*r-(2*D+E)*t+(A*D-B*C)*(r-t)/F)/2/(F+A+B)
        y=((1-R)*S-(2*A+E)*r-(2*B+E)*t-(A*D-B*C)*(r-t)/F)/2/(F+C+D)
        return rho2,x,r,t,y
    p,B,C,H,R=sp.symbols('p B C H R')
    g,x1,r,t,y1=dak2(H*p,H*(1-p),C*p,C*(1-p),sp.S.Zero,B)
    L=(g,x1,r*p+t*(1-p),y1)
    g,x1,r,t,y1=dak2(B,C*(1-p),H*p,sp.S.Zero,H*(1-p),C*p)
    D=(g,x1,r,t*(1-p)+y1*p)
    for l,k in [(L,dak(H,C,B)),(D,dak(B,H,C))]:
        assert all(sp.cancel(i-j)==0 for i,j in zip(l,k))
    return dict(EG_to_C=[0]*4,EA_to_D=[0]*4)

def angular():
    import sympy as s
    h,L=s.symbols('h L')
    w2=1-h*h
    I=L/h;J=(I-1)/h**2; K=(J-s.Rational(1,3))/h**2
    a=h;b=w2/h**2*(L-h);c=w2**2/h**4*(h+h/(2*w2)-3*L/2)
    f=b*J+(a-b)*(I-J)/2-c*K-3*(b-c)*(J-K)-3*(a-2*b+c)*(I-2*J+K)/8
    r=s.symbols('r')
    P=s.cancel(f*h).subs(h,1/r).expand().cancel().expand()
    Q=0
    # d(sech(L) Q)/dL = sech(L) [dQ/dL + (1-r**2)dQ/dr - Q/r].
    while s.degree(P,r)>1:
        n=s.degree(P,r)
        T=-P.coeff(r,n)*r**(n-1)/(n-1)
        Q+=T
        P=(P-(s.diff(T,L)+(1-r*r)*s.diff(T,r)-T/r)).expand()
    assert s.expand(P-5*L**2/16+s.Rational(2,3))==0
    assert s.series(Q.subs(r,s.coth(L)),L,0,2).removeO()==2*L/3
    A=-16*s.pi/3
    B=-16*(5*s.pi**3/128-s.pi/3)
    assert s.simplify(A+B+5*s.pi**3/8)==0
    return dict(primitive=str(s.collect(Q.expand(),L)),residual=str(P),A=str(A),B=str(B),result=str(A+B))

def triple():
    """Y to zero, using homogeneity to set s12=1."""
    rows=defaultdict(q.new)
    for ds,j,l,w in q.blocks():rows[ds]+=(l+1)*4**j*w
    wt=(0,0,0,0,1,1,0,1,0,0)
    def low(P,w=wt):
        td=P.to_dict()
        W={e:sum(int(k)*l for k,l in zip(e,w)) for e in td}
        m=min(W.values())
        return (m,q.ctx(5).from_dict({e:n for e,n in td.items() if W[e]==m}))
    sums=Counter(); terms=[]
    for ds,R in rows.items():
        if not R:continue
        m=low(R)[0]-sum(low(q.mass(i))[0] for i in ds)
        assert m>=-2
        if m==-2:
            terms.append((ds,low(R)[1]))
            sums|=Counter(ds)
    def sub(p):return p.compose(one,x,X,b,y,Y,c,u,c*x,c*X)
    num=sum(sub(R)*prod(sub(low(q.mass(i))[1]) for i in (sums-Counter(ds)).elements()) for ds,R in terms)
    den=prod(sub(low(q.mass(i))[1]) for i in sums.elements())*1024
    D=v.antenna('B40i',dict(s13=F(y),s14=F(Y),s34=F(u),s12=F(c),s23=F(z),s24=F(Z))).simplify()
    B=F(sub(low(D.n)[1]),sub(low(D.d)[1]))
    aa=one+x+X; C=c*aa
    T=F(b*b+C*C+2*aa*(aa+b+C),b*C*8)
    assert low(D.n)[0]-low(D.d)[0]==-2
    assert not (F(num,den)-B*T).n
    E=v.antenna('E40i',dict(s13=F(y),s14=F(Y),s34=F(u),s15=F(c),s35=F(z),s45=F(Z))).simplify()
    assert low(E.n)[0]-low(E.d)[0]==-2
    assert not (F(low(E.n)[1],low(E.d)[1])-F(low(D.n)[1],low(D.d)[1])).n
    return dict(groups=len(terms),before_cross=[len(num),len(den)],RR_error=0,EG_error=0)

def verify():
    obs,stats=rr()
    target=F(P,8)*(v6ds.a40(*map(F,(a,b,A,c,B,H)))+v6ds.a40(*map(F,(a,A,b,B,c,H))))
    err=obs-target
    assert not err.n, len(err.n)
    E=v.antenna('E40i',dict(s13=F(x),s14=F(X),s34=F(u),s15=F(b),s35=F(z),s45=F(Z)))
    D=v.antenna('B40i',dict(s13=F(x),s14=F(X),s34=F(u),s12=F(b),s23=F(z),s24=F(Z)))
    el=project(E,2)
    bl=project(D,2)
    G=bl+F(P)*v.triple('Q30y5map',*map(F,(A,b,H)))
    C=F(P)*v.triple('sd30y5map',*map(F,(b,A,H)))
    L=F(P)*v.triple('sd30y5map',*map(F,(A,b,H)))
    assert not (G-C).n, (G-C).simplify().n
    assert not (el-G-L).n,(el-G-L).simplify().n
    return dict(RR_groups=stats,RR_residue_monomials=[len(obs.n),len(obs.d)],RR_error=0,E_G_error=0,E_A_error=0,soft_endpoints=weights(E,D),maps=maps(),M0=angular(),triple=triple())
if __name__=='__main__':
    out=verify()
    (v.ROOT/'results/v8ds.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
