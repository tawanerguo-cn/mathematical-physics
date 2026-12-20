"""Real finite-part primitives on the PP, PG, PS and SS monomial charts.

The output is the mass u and the analytic continuation of the density with
linear endpoint log shifts. The full chart Jacobian is included. No Monte Carlo.
For SS this original atlas represents twice the low-r half. The primary
mapping is asymmetric. The full answer averages it with the reflected chart
as in v20ab_fastss. See the erratum in derivations/v20ab_closure.md.
"""
from types import FunctionType
from math import prod
from flint import arb,ctx
from v20ab_rrfan import factors,det,ROOT
from v20ab_sphere import Sphere
import v20ab_kernel as kernel
import v20ab_pp as pp
import json

def local(f,**replacements):return FunctionType(f.__code__,{**f.__globals__,**replacements},f.__name__,f.__defaults__)

def angular(kind,bits,M,shift,prefix=None):
    Y,chi,_=factors(kind,bits)
    def weight(f):return sum(t*f.val(v) for t,v in zip(shift,M))
    def singlekey(k,g):
        if kind in ('PP','PG','GP'):return str(k)
        return ('1_' if g else '0_')+('D' if k in (3,6) else 'E')
    class Primitive(Sphere):
        def __init__(self,*args,**kwargs):
            super().__init__(*args,**kwargs)
            self.mix=kind in ('PS','SS')
            self.g=self.mix and self.lines[3][0]!=0
            self.pre='1_' if self.g else '0_'
        def single(self,k,j):
            if j!=1 or self.lines[k][2]:return super().single(k,j)
            old=self.log
            try:
                delta=-weight(chi[singlekey(k,self.g)])
                self.log=lambda x:arb.log(x)+delta
                return super().single(k,j)
            finally:self.log=old
        def pair(self,k,j,l,h):
            first=self.lines[k][2];second=self.lines[l][2]
            if first and second:
                # Distinct PP light directions. Opposite light poles of a mixed
                # pair are parallel affine forms and are eliminated earlier.
                assert kind=='PP'
                delta=weight(Y['external2'])
            elif first or second:
                p,q=(k,l) if first else (l,k)
                key=singlekey(q,self.g)
                if self.mix:
                    side=int(p==5)^int(q in (6,7))
                    w=Y[self.pre+'prop'+str((6 if q in (3,6) else 8)+side)]
                else:
                    w=Y[key+'0']
                delta=2*weight(w)-weight(Y[key+'1'])
            elif self.mix:
                same=(k in (3,4))==(l in (3,4))
                delta=-weight(chi[self.pre+('same' if same else 'opposite')])
            else:delta=-weight(chi['36' if kind=='PP' else '34'])
            old=self.log
            try:
                self.log=lambda x:arb.log(x)+delta
                return super().pair(k,j,l,h)
            finally:self.log=old
    return Primitive,weight

def trace(T,alpha,beta,u,S,m0,m11,m12,m22):
    # The residual polar component orthogonal to a,b,K follows from |n|^2=1.
    g12=alpha*beta-2*u*S
    perp=m0-(beta*beta*m11+alpha*alpha*m22-2*g12*m12)/(4*u*S*(alpha*beta-u*S))
    return (T[0]*m0+(T[1]*m11+T[2]*m12+T[3]*m22)/(4*u)+T[4]*S*perp)/8
def ps_spin(z,x,S,u,a,b):
    L=z*x*(a+b)-(a-u);N2=L*L+4*x*x*u*z*(1-z)
    K=2*x*z*(1-z)*(a+b)+(2*z-1)*L
    V=4*z*(1-z)*S*(a*b-u)
    f=u*x/N2
    m2=f**2*(K*K+V/2)
    m3=f**3*K*(K*K+3*V/2)
    m4=f**4*(K**4+3*K*K*V+3*V*V/8)
    q=2*z*x;r=2-q;c=u-a;d=-b-u
    return (m2,c*c*m2+2*q*c*m3+q*q*m4,
            c*d*m2+(q*d+r*c)*m3+q*r*m4,d*d*m2+2*d*r*m3+r*r*m4)
def ss_spin(g,t,u,S,a,b,cosine):
    alpha=a-u;beta=b-u
    d1=((a-u)*(a+b)-2*(1-b)*u)/(t*(1-g))
    d2=((b-u)*(a+b)-2*(1-a)*u)/(t*(1-g))
    f=(1-cosine*cosine)/2
    return (1,f*alpha**2+(1-3*f)*d1*d1,
             f*(alpha*beta-2*u*S)+(1-3*f)*d1*d2,f*beta**2+(1-3*f)*d2*d2)

def node(kind,z,bits,M,xi,shift=None,active=None):
    """Map unit-cube coordinates xi. If a coordinate is bounded away from
    zero in a subbox, its entry in active must be False. shift is the formal
    change in log xi. Omit it for the ordinary integrand."""
    n=len(bits)
    M=tuple(map(tuple,M))
    if shift is None:shift=[0]*n
    if active is not None:shift=[y if flag else 0 for y,flag in zip(shift,active)]
    xi=[a if isinstance(a,arb) else arb(str(a)) for a in xi]
    z=z if isinstance(z,arb) else arb(str(z))
    q=1/(1+(1-z).sqrt())
    cuts={'PS':0,'SS':2}.get(kind,1)
    radii=[prod(a**m[i] for a,m in zip(xi,M))/(1 if i<cuts else 2) for i in range(n)]
    U=[1-y if side else y for y,side in zip(radii,bits)]
    jac=det(M)*prod(radii)/prod(xi)
    scalar,weight=angular(kind,tuple(bits),M,shift)
    if kind in ('PP','PG','GP'):
        j,t,h=U
        X=q*j;Y=(1-X)/(1-z*X)
        g=z*X*Y
        m=(1-t)*(1-g*t)
        r=1-h;u=h*m
        x=X*t;y=Y*t
        if kind=='GP':x,y=y,x
        fixed=local(pp.fixed,Sphere=scalar)
        f=fixed(x,y,z,r,kind!='PP',arb.sqrt,arb.log)[0]
        obj=f/h
        if kind=='PP':
            G=pp.borntrace(1-x,1-y,m,z*x*y)
            logZ=(z*m/(1-z+z*m)).log()+weight(factors(kind,tuple(bits))[0]['external2'])
            obj-=8*G*logZ/m
        return u,jac*q*t*(1-g)/(1-z*X)*(x*y)**2*obj/(24*r)
    if kind=='PS':
        w,v,t,l=U
        g=w*v;d=1-g;s=1-t;R=1-t*g
        A=w+z*(1-w)*(1-v)
        B=1-A;D=1-t*A
        x=s*R/D
        u=t*t*g;S=s*R
        a=t*(g+s*(A-g)/D);b=1-x
        spin=ps_spin(z,x,S,u,a,b)
        pref=2*d*S*S/(g*D**3)
    elif kind=='SS':
        j,k,t,l=U
        X=q*j;Y=(1-X)/(1-z*X)
        g=z*X*Y;d=1-g
        u=t*t*g;S=(1-t)*(1-g*t)
        a=t*(g+d*k/2);b=t*(1-d*k/2)
        spin=ss_spin(g,t,u,S,a,b,(X-Y)/d)
        pref=q*t**3*X*Y*d/(z*(1-z*X))
    else:raise ValueError(kind)
    mixed=local(kernel.mixed,Sphere=scalar)
    if kind=='PS':
        T=local(kernel.op,mixed=mixed)(S,a-u,b-u,u,l,arb.sqrt,arb.log)[0]
    else:
        Q=mixed(S,a-u,b-u,u,l,False,arb.sqrt,arb.log)
        born=kernel.born(S,a-u,b-u,u)
        h=1-l
        T=[h*S/2*val-(-2*h+h*h/2)*b0/l for val,b0 in zip(Q,born)]
    return u,jac*pref*trace(T,a-u,b-u,u,S,*spin)

def atlas():return json.loads((ROOT/'data/v20ab_rrfan.json').read_text(encoding='utf-8'))
def sample():
    records=[]
    with ctx.workdps(80):
        for kind,p in atlas().items():
            for r in p['data']:
                b=r['bits'];M=r['charts'][0]['M']
                pp=['.38','.42','.56','.46'][:len(b)]
                args=(kind,'.5',b,M,pp)
                u,h=node(*args)
                x=node(*args,[1]*len(b))[1]
                y=node(*args,[-1]*len(b))[1]
                assert (x+y-2*h).contains(0) and h.is_finite()
                records.append(dict(kind=kind,bits=b,M=M,xi=pp,u=u.str(24),value=h.str(24),sum_log_derivative=(x-h).str(24)))
            print(kind,len(records),flush=True)
    (ROOT/'results/v20ab_rrnode.json').write_text(json.dumps(records,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':sample()
