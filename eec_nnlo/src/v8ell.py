"""Certified logarithm-weighted periods on the fixed RR fibre. See derivations/v8ell.md.
Input R(t) rational. Internal real poles use the common-contour finite part.
Outputs omit the external 1/(2L) from the two v residues.
"""
import json,sys
from math import comb
from flint import arb,acb,arb_series as RS,acb_series as CS,ctx,fmpq_poly as P,fmpq as Q
from mpmath import mp
from v7energy import sample,root,v,real
from v7curve import system

def shape_data(shape):
    z,S,rs,qs,_=shape
    T=z*S/(1-z+z*S)
    _,f,g,_=system(shape)
    def pair(A):
        assert A[2]==-1
        u=A[1]/2;w=u**2+A[0]
        return [arb(u)+s*arb(w).sqrt() for s in (-1,1)]
    a,b,c,d=sorted(pair(f)+pair(g))
    assert 0<a<b<c<d
    return (a,b,c,d,*map(arb,(rs[2],qs[2],T,1-z*(1-S))))

def cauchy(F): # monomial to Chebyshev, F=sum c_j T_j
    C=[arb(0)]*len(F)
    for i,f in enumerate(F):
        a=f/(1<<i)
        for j in range(i//2+1):
            C[i-2*j]+=a*(comb(i,j)*(1 if i==2*j else 2))
    return C

def polyval(poly,x):
    s=x*0
    for a in reversed(poly):s=s*x+a
    return s

class LogGram:
    def __init__(self,shape,N=160,rho=None):
        self.data=a,b,c,d,r,q,T,h=shape_data(shape)
        self.m=m=(b+c)/2;self.D=D=(c-b)/2
        p0=(1-q)*(1-r*h)/(h*T);p1=(1-r)*(1-q*h)/(h*T)
        assert 0<h<1 and c<p0 and c<p1
        # Analyticity from g(w,t)>0. sqrt(D3) cancels when the roots meet.
        R=((m-a)/D).min((d-m)/D).min((p0-m)/D).min((p1-m)/D)
        if rho is None:rho=(1+19*R)/20
        self.rho=rho=arb(rho)
        assert 1<rho<R
        lo=m-rho*D;hi=m+rho*D
        gl=(h*h*T*(p0-hi)).min(h*T*(p1-hi))
        self.M=(1-h)/(gl*((lo-a)*(d-hi)).sqrt())
        self.N=N
        ctx.cap=N
        t=RS([m,D])
        j=1+h*(r*q-T*t)
        delta=(j*j-4*h*r*q).sqrt()
        def logpart(x):
            return ((delta+x)/(delta-x)).log()
        F=(logpart(2*r-j)+logpart(j-2*h*r))/(delta*((t-a)*(d-t)).sqrt())
        self.F=[F[i] for i in range(N)]
        assert all(f.is_finite() for f in self.F)
        self.C=cauchy(self.F)
    def tail(self,k=0):
        N=self.N;rho=self.rho
        return self.M*rho**(-N)*sum(comb(N,k-j)*rho/(rho-1)**(j+1) for j in range(k+1))
    def integrate(self,num,den):
        assert den and num.gcd(den).degree()==0
        a,b,c,d,*_=self.data
        N,m,D=self.N,self.m,self.D
        poly,rem=divmod(num,den)
        A=arb(0);err=arb(0)
        if poly:
            ctx.cap=N+poly.degree()
            p=polyval(list(map(arb,poly.coeffs())),RS([m,D]))
            z=p*RS(self.F)
            A=sum(z[2*i]*comb(2*i,i)/(1<<(2*i)) for i in range((ctx.cap+1)//2))
            err=self.tail()*sum(abs(arb(x))*c**i for i,x in enumerate(poly.coeffs()))
        interior=[];outer=[];eta=arb(1)/4
        for pole,k in den.complex_roots() if den.degree() else []:
            # coefficient c_{p,j} of (t-p)^(-j) = num divided by stripped den, jet k-j
            k=int(k);ctx.cap=k*2
            p=CS([pole,1])
            dp=polyval(list(map(acb,den.coeffs())),p)
            assert all(dp[i].contains(0) for i in range(k))
            ctx.cap=k
            p=CS([pole,1])
            coeff=polyval(list(map(acb,rem.coeffs())),p)/CS([dp[i+k] for i in range(k)])
            u=(p-m)/D
            inside=pole.imag.is_zero() and b<pole.real<c
            if inside:
                s=acb(0,1)*(1-u*u).sqrt()
                interior.append([pole.real.str(18),k])
            else:
                if pole.imag.is_zero():
                    assert pole.real<b or pole.real>c
                    s=(u*u-1).sqrt()*(1 if pole.real>c else -1)
                else:
                    s=(u-1).sqrt()*(u+1).sqrt()
                outer.append([pole.str(18),k])
                eta=eta.min(abs(u[0]+s[0]).log()/2)
                dist=(b-pole.real).max(pole.real-c).max(abs(pole.imag))
                assert dist>0
            # Integral divided by pi, evaluate the decaying Chebyshev root
            y=1/(u+s)
            L=-polyval(self.C,y)/(s*D)
            for j in range(1,k+1):
                cc=coeff[k-j]
                A+=(cc*L[j-1]).real
                err+=abs(cc)*(self.tail(j)/D**j if inside else self.tail()/dist**j)
        assert eta>0
        ans=(A+arb(0,err.upper()))*arb.pi()
        assert ans.is_finite()
        return ans,dict(interior=interior,outer=outer,eta=eta.str(16),tail=(arb.pi()*err).str(12))
    
def direct(shape,num,den,eta=0):
    # complex contour on the t sheet below real internal poles, independent v roots
    z,S,rs,qs,_=shape
    T=real(z*S/(1-z+z*S));h=real(1-z*(1-S));r=real(rs[2]);q=real(qs[2])
    _,f,g,_=system(shape)
    a,b,c,d=sorted(t for F in (f,g) for t in mp.polyroots([real(F[i]) for i in (2,1,0)]))
    m=(b+c)/2;D=(c-b)/2
    N=list(map(real,reversed(num.coeffs())));E=list(map(real,reversed(den.coeffs())))
    def fn(th):
        angle=th+1j*eta*mp.sin(th)
        t=m+D*mp.cos(angle)
        J=1+h*(r*q-T*t)
        w=mp.sqrt(J*J-4*h*r*q)
        v1=((J-w)/(2*r)-h)/(1-h)
        v2=((J+w)/(2*r)-h)/(1-h)
        L=mp.log((v1-1)/v1)-mp.log((v2-1)/v2)
        return (1+1j*eta*mp.cos(th))*L/(w*mp.sqrt((t-a)*(d-t)))*mp.polyval(N,t)/mp.polyval(E,t)
    return mp.quad(fn,[0,mp.pi/2,mp.pi]).real

def evaluate(shape,tab,N,check):
    E=LogGram(shape,N)
    out=dict(N=N,prec=ctx.prec,rho=E.rho.str(25),M=E.M.str(15),values={})
    for key,(n,d) in tab.items():
        A,data=E.integrate(n,d)
        data['ball']=A.str(50)
        assert A.rel_accuracy_bits()>78
        if check:
            eta=arb(data['eta']).lower().mid()
            if data['interior']:
                delta=mp.mpf(eta.str(22,radius=False))
            else:delta=mp.zero
            directval=direct(shape,n,d,delta)
            data['direct']=mp.nstr(directval,45)
            err=abs(arb(data['direct'])-A)/(1+abs(A))
            assert err<arb('1e-22')
            data['scaled_difference_bound']=err.upper().str(8)
        print(key,A.str(30),'inside',len(data['interior']),flush=True)
        out['values'][key]=data
    return out

def run(quick=False):
    old=ctx.prec,ctx.cap,mp.dps
    try:
        ctx.prec=512;mp.dps=63
        shape=sample(5)
        tab={'t'+str(i):(v**i,P([1])) for i in range(5)}
        tab['test']=(1+v**12,(2*v-1)**3*(v*v+1)**2*(v+7)*(3*v-2))
        obj={'type':'Integral R(t) log-ratio dt/sqrt(D1 D2 D3), no external factors. Interior poles use the common-contour finite part only.',
           'shape':str(shape),'basis':evaluate(shape,tab,150,not quick)}
        f=root/'results/v8trace.json'
        if f.exists():
            data=json.loads(f.read_text())['colors']
            tab={k:tuple(P(list(map(Q,a))) for a in row['R']) for k,row in data.items()}
            obj['actual']=evaluate(shape,tab,210,not quick)
        if not quick:
            (root/'results/v8ell.json').write_text(json.dumps(obj,indent=1)+'\n')
        return obj
    finally:ctx.prec,ctx.cap,mp.dps=old
if __name__=='__main__':run('--quick' in sys.argv)
