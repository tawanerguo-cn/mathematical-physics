"""Verify N=1 off-cut identities at rational points with W regulator retained."""
from math import prod
from collections import defaultdict
from flint import fmpq as Q
import sympy as sy
from v20rfour import generate
from v20rfamix_base import rows,denominator,results
from v20rfamix_lift import jplans
import v20rfamix_master as ref
import json

colors=(0,1,2,4)
points=[(3,4,5,6,7,8,9,10,11,'2/5','1/13'),
        (7,3,12,2,9,14,1,3,3,'-1/9','-2/11')]

class Check:
    def __init__(self,point):
        self.X=tuple(map(Q,point[:4]))
        self.D=tuple(map(Q,point[4:9]))
        self.b,self.o=map(Q,point[9:])
        x,y,r,s=self.X
        E,U,R,F,Z=self.D
        A=x*r*E+x*y+y*r*R
        T=x*r*E+x*s*U+r*s*Z
        W=A+T-x*r*E+y*s*F
        self.mass={7:A,13:T,15:W}
        self.energy={7:x+y+r,13:x+r+s}
        self.sig=x+y+r+s
        self.cache={}
    def value(self,I,J,V):
        sig=self.sig
        norm=prod(self.mass[k]for k in I)*prod(self.energy[k]for k in J)
        data=defaultdict(Q)
        cache=self.cache
        for c,j,X,d,n,q,o in V:
            assert c in colors,c
            key=tuple(X)+tuple(d)
            if key not in cache:
                cache[key]=prod(x**k for x,k in zip(self.X+self.D,key))*sig**(-sum(X))
            data[c]+=Q(n,q)*self.b**j*self.o**o*cache[key]
        return {c:v*sig**(-5+2*len(I)+len(J))/norm for c,v in data.items()}
    def lifted(self,tag,c,i):
        x,y,r,s=self.X
        E,U,R,F,Z=self.D
        b,o=self.b,self.o
        A,T,W=self.mass.values()
        H=s*(Z if i else U)
        u=r*E/y
        sig=self.sig
        # Gradient of the exact Gram polynomial, at fixed A,T,W,H.
        def gram(e=E,g=s,X=x,Y=r):
            P,Q0=(H,(T-X*Y*e-X*H)/Y)if not i else ((T-X*Y*e-Y*H)/X,H)
            N=(W-T-A+X*Y*e)/y
            D=(A-X*Y*e-X*y)/(y*Y)
            # Gram determinant of e, p2, s*p3.
            a0=1+e-D
            b0=g+P-N
            c0=g*e+P-Q0
            return 4*g*e*P+a0*b0*c0-c0*c0-g*P*a0*a0-e*b0*b0
        def deriv(f):
            return (8*(f(1)-f(-1))-f(2)+f(-2))/12
        G=gram()
        de=deriv(lambda t:gram(E+t))
        ds=deriv(lambda t:gram(g=s+t))
        # G has only powers -2..3 in either x or r. Use exact interpolation.
        def gradient(f,j):
            nodes=tuple(Q(k,20)for k in range(-3,4)if k)
            d=sum(f(k)*(j+k)**2/k*prod(-a/(k-a)for a in nodes if a!=k)for k in nodes)
            return (d-2*j*G)/j**2
        dx=gradient(lambda t:gram(X=x+t),x)
        dr=gradient(lambda t:gram(Y=r+t),r)
        def at(z):
            return Q(str(sy.sympify(z).subs({
                ref.x:sy.Rational(str(-x/y)),ref.s:sy.Rational(str(-s/y)),
                ref.u:sy.Rational(str(u)),ref.b:sy.Rational(str(b)),ref.reg:sy.Rational(str(o))})))
        weight=A*T*W*H*sig
        coeff=ref.coefficients(1,c,ref.reg)
        if tag=='J':
            if c not in (0,1):return Q(0)
            fs,fx,fv,M=map(sy.sympify,jplans()[str((c,i))])
            assert at(M)==at(coeff['Z'if i else 'U'])
            Gx=x*(dx-dr)+(x*E/r-A/(x*r))*de
            ux=-A/(x*y)
            L=3+2*b-i+(2-2*b-i)*x/r
            if i:
                h=-y*r/u;hx=h*(-x/r-ux/u)
                hv=-y*r*(1+u);hd=-y*r
            else:
                p=y*r**2/(x*u)
                h=p+y*r/R;hx=h*(-1-2*x/r)-p*ux/u
                hv=y*r**2/x;hd=0
            t=at(fs);ts=-at(fs.diff(ref.s))/y
            d=at(fx);dd=-x/y*at(fx.diff(ref.x))+ux*at(fx.diff(ref.u))
            v=at(fv);vd=at(fv.diff(ref.u))
            a=((-5-8*b+2*o)*t+sig*ts)*h*G+b*sig*h*t*ds
            a+=(L*h*d+hx*d+h*dd)*G+b*h*d*Gx
            a+=(hd*v+hv*vd)*G+b*hv*v*y/r*de
            a+=at(M)*sig*y*s**2*R**i
            return a/(weight*(x+y+r))
        def rel(m):
            return (m*u**(m-1)*G+b*u**m*y/r*de)if m else y/r*de
        shape=ref.sources(c)[0]
        l=2+3*b-o
        if i:
            a=Q(0)
            for j in (3,2):
                for k,z in shape[j,i].items():
                    m=k-1
                    a+=at(z)*(l if j==3 else x/r)*rel(m)/(m+2*b if m else 2)
            return a*y*r/(s*weight)
        q=defaultdict(Q)
        for j in (3,2):
            for k,z in shape[j,i].items():
                q[k]+=at(z)*(l if j==3 else 1)
                if j==3:q[k+1]+=at(z)*l
        cm2=q[-1]/(2*b-2)
        c0=q[2]/3
        cm1=(q[1]-2*c0)/(3*b-1)
        a=(-y*r**2/x)*(cm2*rel(-2)+cm1*rel(-1)+c0*rel(0))
        ge=x*dx+r*dr-(E+A/(x*r))*de
        C=at(coeff['Istar'])/(2+3*b-2*o)
        h1=-y**2/(x*E**2)
        h2=r*y/(x*E)
        h=h1+h2+r/R
        dh=h+(2*h1+h2)*A/(x*r*E)
        a+=C*((((2+4*b)*h+dh)*sig-(5+8*b-2*o)*(x+r)*h)*G+b*sig*h*ge)
        a+=at(coeff['Istar'])*x*y*sig**2
        return a/(s*weight)

def run():
    checks=[Check(p)for p in points]
    vals=[defaultdict(Q)for h in checks]
    def add(tag,I,J,V,sign=1):
        for h,out in zip(checks,vals):
            for c,v in h.value(I,J,V).items():out[tag,c]+=v*sign
    counts=defaultdict(int)
    for tag in ('plain','special','direct','S','J'):
        for I,J,l,V in rows(tag):
            counts[tag]+=len(V)
            if tag in ('plain','special','direct'):add('base',I,J,V)
            if tag=='special':add('srcJ'if J else'srcS',I,J,V)
            if tag in ('S','J'):add(tag,I,J,V)
    for I,J,V in generate(1,True,groups=((7,13,15),(7,13,15,15))):
        add('base',I,J,V,-1)
        counts['reference']+=len(V)
    delta=[]
    for h,data in zip(checks,vals):
        for c in colors:
            assert not data['base',c],(c,data['base',c])
            for tag in ('S','J'):
                z=data['src'+tag,c]-data[tag,c]/denominator(tag,h.b,h.o)
                z-=sum(h.lifted(tag,c,i)for i in range(2))
                print(c,tag,z,flush=True)
                assert not z,(c,tag,z)
                delta.append(str(z))
    output=dict(rows=counts,points=points,residuals=delta)
    (results/'v20rfamix_point.json').write_text(json.dumps(output,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
