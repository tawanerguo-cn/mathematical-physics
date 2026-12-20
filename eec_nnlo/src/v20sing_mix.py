"""The remaining y integral of the mixed singlet box, for fixed v,e.
The only algebraic factors are individual quadratic roots. Each summand
thus has a genus-zero GPL primitive. Here we evaluate by local series."""
from v20sing_mixphi import load,shift,A,rootQ,jump,write_term,Q,root
from v20sing_banchor import C,R,P,S,ctx,as_poly,Poly
from functools import lru_cache
from collections import defaultdict
from math import prod
import json,time

@lru_cache(None)
def data():
    out=load('mixphi')
    def pack(row):
        def pol(items):
            return [(j,k,m,h,Q(c))for (j,k,m,h),c in items]
        return [pol(L)for L in row]
    return {k:{i:pack(r)for i,r in row.items()}for k,row in out.items()}

def qpol(v,e,z):
    a=[v**i for i in range(50)]
    b=[e**i for i in range(50)]
    c=[z**i for i in range(50)]
    @lru_cache(None)
    def powers(k,m,h):return a[k]*b[m]*c[h]
    def poly(F):
        out=Poly()
        for j,k,m,h,w in F:out[j]+=w*powers(k,m,h)
        return out
    return poly
def fixed(F,v,e,z):
    return qpol(v,e,z)([(j,k,m,h,Q(w))for (j,k,m,h),w in write_term(shift(F))[0]])
def exact(A,B):
    c,r=divmod(A,B);assert not r
    return c
def simpl(a,b):
    g=a.gcd(b)
    return exact(a,g),exact(b,g)
def atfixed(v,e,z):
    at=qpol(v,e,z)
    D=Poly([1]);pieces={}
    for k,row in data().items():
        for i,(a,b) in row.items():
            f,g=simpl(at(a),at(b))
            D*=exact(g,D.gcd(g))
            pieces[k,i]=(f,g)
    weights={k:as_poly((a*exact(D,b)).coeffs())for k,(a,b)in pieces.items()}
    return D,weights
def zeros(T):return [(r,int(n))for r,n in T.complex_roots()]
def li(x):return x.polylog(2)

class Mixed:
    def __init__(self,t,q,z):
        assert 0<t<1 and 0<q<1 and 0<z<1
        self.t=t;self.q=q;self.z=z
        self.v=v=t**2*q;self.e=e=(1-t)*(1-t*q)
        self.lo=C(1-t);self.hi=C(1-t*q)
        self.I=-2*(li(C(t))-li(C(t*q))+C(v).log()*C((1-t)/(1-t*q)).log()/2)/(t*(1-q))
        self.D,self.weights=atfixed(v,e,z)
        self.Da=as_poly(self.D.coeffs())
        self.conics={i:fixed(F,v,e,z)for i,F in dict(I=A,**rootQ).items()}
        self.jumps={i:fixed(F,v,e,z)for i,F in jump.items()}
        self.conic={i:as_poly(g.coeffs())for i,g in self.conics.items()}
        self.J={i:as_poly(g.coeffs())for i,g in self.jumps.items()}
        self.poles=zeros(self.D)
        for g in self.conics.values():self.poles.extend(zeros(g))
        h0=v-e
        # logs, L0/L1, and rational dlog derivatives
        self.poles.extend((C(r),1)for r in [0,1,-h0,1-h0,e,1-v])
        self.bad=0.
        self.steps=0
    def phi(self,y):
        c=C(y)
        return {k:1 if v(c).real>0 else -1 for k,v in self.J.items()}
    def basis(self,a,d):
        v=C(self.v);e=C(self.e);I=self.I
        h=S([a+v-e,d]);j=S([1-a,-d])
        hh=h[0];jj=j[0]
        V=v.log();M=e.log()
        H=h.log();J=j.log()
        U=H-J
        R=(h-v).inv()*d;T=(h-1).inv()*d
        Rj=(j-v).inv()*(-d);Tj=(j-1).inv()*(-d)
        Hr=h.inv()*d;Jr=j.inv()*(-d)
        def F(t):return -li(1-v/t)-li(1-1/t)
        E0=F(hh)+F(jj)+li(1-v/(hh*jj))-(hh/jj).log()**2/2
        dE=R*(V-H)-T*H+Rj*(V-J)-Tj*J
        # h*j-v has simple zeros at the y endpoints. Its log prefactor
        # H+J-V vanishes there. Use analytic division, including the derivative.
        for r in (self.lo,self.hi):
            if (a-r).contains(0):
                G=H+J
                dE+=S(G.coeffs()[1:])
            else:dE+=(H+J-V)*S([a-r,d]).inv()*d
        vals={'one':S([1]),'lnv':S([V]),'lne':S([M]),'I':S([I]),'E':dE.integral()+E0,'lnr':H,'lnu':J}
        for label,s,l,r,b,w in (('r',h,H,R,T,Hr),('u',j,J,Rj,Tj,Jr)):
            f0=F(s[0])-(M-l[0])**2/2+(M-V)*M/2
            f1=(r*(V-l)-b*l+w*(l-V+M)).integral()+f0
            vals['B'+label]=f1+((e-v-1)/2+v*s.inv())*I
            for k,vv in [('v',v),('w',C(1))]:
                Q0=(1-s/vv).inv()
                f=(l-vv.log())*Q0
                vals['L0'+label+k]=f
                vals['L1'+label+k]=(f+1)*Q0
        return vals
    def segment(self,a,d,branch,point=False):
        # Integral from a to a+d. For point=True return coefficient at a.
        self.steps+=1
        var=P([a,d])
        den=self.Da(var).coeffs()
        skip=0
        while den[skip].contains(0):skip+=1
        G=self.basis(a,d)
        aux={k:S(V(var).coeffs()).sqrt().inv()for k,V in self.conic.items()}
        aux.update({k:S([v])for k,v in branch.items()})
        A={i:S([]) for i in aux}
        for (k,i),F in self.weights.items():
            A[i]+=S(F(var).coeffs())*G[k]
        num=sum((v*aux[i]for i,v in A.items()),S([]))
        F=num/S(den[skip:])
        self.bad=max(self.bad,max((float(abs(F[i]).upper())for i in range(skip)),default=0.))
        if point:return F[skip]
        return d*sum((F[i]/(i-skip+1) for i in range(skip,ctx.cap)),C(0))
    def point(self,y):
        return self.segment(C(y),C(1),self.phi(y),True)
    def cuts(self):
        out=[self.lo,self.hi]
        for p,n in self.poles+sum((zeros(G)for G in self.jumps.values()),[]):
            if not p.imag.contains(0):continue
            if self.lo.real<p.real<self.hi.real and not any((p-r).contains(0)for r in out):out.append(p)
        return sorted(out,key=lambda x:float(x.real))
    def radius(self,a):
        return min(float(abs(s-a))for s,n in self.poles if not (s-a).contains(0))
    def value(self,ratio=.44):
        out=C(0)
        cuts=self.cuts()
        for L,R0 in zip(cuts,cuts[1:]):
            branch=self.phi((L+R0)/2)
            a=L;b=R0
            for step in range(500):
                r0=ratio*self.radius(a)
                r1=ratio*self.radius(b)
                gap=float((b-a).real)
                if gap<=max(r0,r1):
                    if r0>=r1:out+=self.segment(a,b-a,branch)
                    else:out-=self.segment(b,a-b,branch)
                    break
                if r0>=r1:
                    out+=self.segment(a,C(r0),branch)
                    a+=C(r0)
                else:
                    out-=self.segment(b,C(-r1),branch)
                    b-=C(r1)
            else:raise ArithmeticError('unresolved cluster of y poles')
        assert out.is_finite()
        return out
def Bqg_density(z,t,q,n=64,dps=95):
    """Remaining two-variable integrand in dt dq, including the orbit factor 4.
    Here q=v/t^2 is independent of z. Returns the truncated acb series value."""
    from fractions import Fraction
    def rat(a):
        f=Fraction(str(a))
        if not 0<f<1:raise ValueError('z,t,q must be interior')
        return Q(f.numerator,f.denominator)
    z,t,q=map(rat,(z,t,q))
    ctx.cap=n;ctx.dps=dps
    return 2*t*t*(1-q)*Mixed(t,q,z).value()
if __name__=='__main__':
    ctx.cap=50;ctx.dps=100
    start=time.perf_counter()
    f=Mixed(Q(16,25),Q(9,50),Q(1,2))
    print('setup',time.perf_counter()-start,[float(x.real)for x in f.cuts()],flush=True)
    print('sample',f.point(Q(3,5)),flush=True)
    print('integral',f.value(),f.steps,f.bad,time.perf_counter()-start,flush=True)

