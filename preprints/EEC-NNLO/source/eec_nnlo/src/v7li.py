"""RR conditional Laurent coefficients through eps^1, only real logs and dilogs.
The angular beta measure is normalized to one. No Laurent expansion at the outer boundaries.
"""
from v7az import *
from dataclasses import dataclass
@dataclass(frozen=True)
class Rat:
    n:P
    d:P
    def __init__(self,n,d=one):
        if not isinstance(n,P):n=P([n])
        if not isinstance(d,P):d=P([d])
        assert d
        g=n.gcd(d)
        object.__setattr__(self,'n',n//g)
        object.__setattr__(self,'d',d//g)
    def __mul__(self,b):
        return Rat(self.n*b.n,self.d*b.d) if isinstance(b,Rat) else Rat(self.n*b,self.d)
    __rmul__=__mul__
    def __truediv__(self,b):return self*Rat(b.d,b.n) if isinstance(b,Rat) else Rat(self.n,self.d*b)
    def __add__(self,b):
        if not isinstance(b,Rat):b=Rat(b)
        return Rat(self.n*b.d+self.d*b.n,self.d*b.d)
    __radd__=__add__
    def __neg__(self):return Rat(-self.n,self.d)
    def __sub__(self,b):return self+(-b)
    def __call__(self,t):return mpval(self.n,t)/mpval(self.d,t)
def at(A,x):return to1(A.subs({'x':x}))
def rat_at(A,x):
    if not A:return Rat(0)
    d=int(A.degrees()[1])
    return Rat(sum(to1(R.from_dict({(i,0):c for (i,k),c in A.terms() if k==j}))*x.n**j*x.d**(d-j) for j in range(d+1)),x.d**d)
def integrated_x(num,den,lo,hi):
    # subtract both endpoints, then integrate the regular angular quotient
    N=num*(hi-lo);D=den*(X-lo)*(hi-X)
    total=Rat(0);logs=[]
    # polynomial at infinity in x
    if N.degrees()[1]>=D.degrees()[1]:
        def expand(p):
            return [Rat(to1(R.from_dict({(i,0):a for (i,k),a in p.terms() if k==j}))) for j in range(p.degrees()[1]+1)]
        q=expand(N);d=expand(D)
        for l in range(len(q)-len(d),-1,-1):
            u=q[l+len(d)-1]/d[-1]
            total+=u*((hi**(l+1)-lo**(l+1))/(l+1))
            for i,t in enumerate(d):q[i+l]=q[i+l]-u*t
    for f,j in den.factor()[1]:
        if not f.degrees()[1]:continue
        assert f.degrees()[1]==1 and j in (1,2)
        B=at(f,Q(0));A=at(f,Q(1))-B;r=Rat(-B,A)
        d=D//f**j
        q=rat_at(d,r);u=rat_at(N,r)/q
        if j==1:b=u/A
        else:
            b=(rat_at(N.derivative('x'),r)-u*rat_at(d.derivative('x'),r))/q/(A*A)
            total+=u/A*(Rat(1,at(f,lo))-Rat(1,at(f,hi)))
        logs.extend([(b,at(f,hi)),(-b,at(f,lo))])
    return total,logs
def zero(x):return abs(x)<mp.eps*10**6
def logabs(x):return (mp.zero if zero(x) else mp.log(abs(x))) if not mp.im(x) else mp.log(x)
def li(x):return mp.re(mp.polylog(2,x)) if not mp.im(x) else mp.polylog(2,x)
def base(r,n):
    if n==1:return logabs(1-r)-logabs(-r)
    return ((0 if zero(1-r) else (1-r)**(1-n))-(0 if zero(r) else (-r)**(1-n)))/(1-n)
def cross(k,r,s):
    if k==0:return base(s,1)
    if zero(r-s):return base(s,k+1)
    return (base(r,k)-cross(k-1,r,s))/(r-s)
def logpole(r,n,s):
    # FP integral log(1-v/s)/(v-r)^n; s=0 denotes log v
    if n==1:
        if zero(s):return li(1/r)
        if zero(r-s):return mp.log(abs(1-1/s))**2/2
        if zero(r):return -li(1/s)
        if zero(r-1):return li(1/(1-s))
        return logabs(1-r/s)*base(r,1)-li((1-r)/(s-r))+li(-r/(s-r))
    def end(t):
        if zero(t-s):return mp.zero
        if zero(t-r):return -1/((n-1)*(s-r)**(n-1))
        return (t-r)**(1-n)*(logabs(t) if zero(s) else logabs(1-t/s))
    return (end(1)-end(0)-cross(n-1,r,s))/(1-n)
def logpower(k,s):
    if zero(s):return -mp.one/(k+1)**2
    if zero(1-s):return -mp.harmonic(k+1)/(k+1)
    return (logabs(1-1/s)-mp.fsum(s**j/(k+1-j) for j in range(k+1))-s**(k+1)*base(s,1))/(k+1)
def parts(t):
    q,rem=divmod(t.n,t.d)
    for f,j in t.d.factor()[1]:
        u=f**j;g,x,_=(t.d//u).xgcd(u)
        assert g==one
        a0=(rem*x)%u
        rr=[]
        if f.degree()==1:rr=[-real(f[0])/real(f[1])]
        elif f.degree()==2:
            a,b,c=map(real,f.coeffs())
            h=mp.sqrt(b*b-4*a*c)
            rr=[(-b+h)/(2*c),(-b-h)/(2*c)]
        else:raise ValueError(f)
        for r in rr:
            # Taylor terms of a0/(v-r_other)^j
            coeff=[mp.fsum(real(x)*mp.binomial(k,l)*r**(k-l) for k,x in enumerate(a0.coeffs()) if k>=l) for l in range(j)]
            for l in range(j):
                if len(rr)==1:p=coeff[l]
                else:
                    s=rr[1] if r==rr[0] else rr[0]
                    p=mp.fsum(coeff[k]*mp.binomial(-j,l-k)*(r-s)**(k-l-j) for k in range(l+1))
                yield r,j-l,p/real(f[f.degree()])**j
    for j,x in enumerate(q.coeffs()):yield None,j,real(x)
def integ(t,f=None):
    # include endpoint logs in the normalization, including log v if f(0)=0
    ls=[]
    if f is not None:
        k=next(j for j,c in enumerate(f.coeffs()) if c)
        ls=[mp.zero]*k
        constant=mp.log(abs(real(f[k])))
        for F,n in (f//v**k).factor()[1]:ls+=roots(key(F))*n
    else:constant=mp.one
    z=mp.zero
    for r,n,c in parts(t):
        if r is None:z+=c*(constant/(n+1)+mp.fsum(logpower(n,s) for s in ls))
        else:z+=c*(constant*base(r,n)+mp.fsum(logpole(r,n,s) for s in ls))
    assert abs(mp.im(z))<mp.sqrt(mp.eps)*(1+abs(z))
    return mp.re(z)
def av(num,den,lo,hi):
    return sum(Rat(at(num,x),at(den,x)) for x in (lo,hi))/2
def expand(shape,pair,g,blocks):
    A,s,m,w=make(shape,pair,g)
    lo=m-w.sqrt();hi=m+w.sqrt()
    assert lo>0
    rest={c:av(a,b,lo,hi) for c,a,b in together(A,s,[(c,q.derivative(),ext,p) for c,q,ext,p in blocks],Q(0))}
    for c,a,b in together(A,s,blocks,Q(0)):
        L=av(a,b,lo,hi)
        t,ls=integrated_x(a,b,lo,hi)
        base1=rest.get(c,Rat(0))-t/2
        ls=[(-u/2,f) for u,f in ls]+[(L*(-2),U),(L*2,A.H)]
        yield c,L,base1,ls,(a,b,lo,hi,rest.get(c,Rat(0)),A.H)
def closed(L,B,ls):
    return integ(L),integ(B)+mp.fsum(integ(t,f) for t,f in ls)
def crosscheck(ob,point):
    # independent endpoint subtraction at one v, no x factorization
    a,b,lo,hi,r,H=ob
    aa,bb=(to1(p.subs({'v':point}),1) for p in (a,b))
    al=aa(lo)/bb(lo);ar=aa(hi)/bb(hi)
    d=(aa*(hi-lo)-bb*((hi-v)*al+(v-lo)*ar))
    num,res=divmod(d,(v-lo)*(hi-v));assert not res
    sub=mp.quad(lambda x:mpval(num,x)/mpval(bb,x),[real(lo),real(hi)])
    return r(real(point))-sub/2-real(al+ar)*mp.log(real(U(point)/H(point)))
def run(src='RRq',pair=(0,2),g=1):
    shape=sample(5)
    start=time.time();data={}
    blocks=list(rrblocks(src))
    for c,L,B,ls,ob in expand(shape,pair,g,blocks):
        print('row',src,c,len(ls),B.d.degree(),[(f.degree(),j) for f,j in B.d.factor()[1]],flush=True)
        z0,z1=closed(L,B,ls)
        def test(t):
            return B(t)+mp.fsum(q(t)*mp.log(abs(mpval(f,t))) for q,f in ls)
        err=0
        for point in (Q(4,19),Q(3,7),Q(8,11)):
            x=test(real(point));y=crosscheck(ob,point)
            err=max(err,abs(x-y)/(1+abs(y)))
        print('closed',mp.nstr(z0,17),mp.nstr(z1,17),'inner',mp.nstr(err,4),round(time.time()-start,2),flush=True)
        def guarded(t):
            extra=max(0,int(-mp.log10(min(t,1-t))))
            with mp.extradps(22+3*extra):
                return test(t)
        with mp.workdps(49):
            a=mp.quad(L,[0,.5,1])
            b=mp.quad(guarded,[0,.45,.72,1])
        ev=max(abs(a-z0)/(1+abs(a)),abs(b-z1)/(1+abs(b)))
        print('outer',mp.nstr(a,20),mp.nstr(b,20),mp.nstr(ev,4),flush=True)
        assert ev < mp.mpf('1e-36') and err<mp.mpf('1e-36'),(c,err,ev)
        data[c]=dict(constant=mp.nstr(z0,42),eps=mp.nstr(z1,42),inner=mp.nstr(err,4),outer=mp.nstr(ev,4))
    return data
if __name__=='__main__':
    mp.dps=75
    for arg in sys.argv[1:]:
        src,g=arg.split('-')
        data=run(src,g=int(g))
        (root/('results/v7li_'+arg+'.json')).write_text(json.dumps(data,indent=1)+'\n')
