# SPDX-License-Identifier: GPL-3.0-or-later
"""Ordered four-quark finite interference: eliminate the full azimuth analytically.
All rational work is over Q before the final real algebraic logarithms/dilogs."""
from flint import fmpq as Q, fmpq_poly as P, arb as R, arb_series as Jet, acb, ctx
from functools import lru_cache
from collections import defaultdict
import s4v3
from math import comb,prod
from fractions import Fraction
from pathlib import Path
import json,time

ROOT=Path(__file__).resolve().parents[1]
one=P([1]);X=P([0,1])
def rat(v):
    f=Fraction(str(v));return Q(f.numerator,f.denominator)
def order(i,j):return ''.join(sorted([i,j]))
def point_chart(pair,z,t,q,Y):
    z,t,q,Y=map(rat,(z,t,q,Y))
    v=t*t*q;e=(1-t)*(1-t*q);D=t**2*(1-q)**2
    if pair in ('12','34'):
        # Y is one scaled energy y/t of this measured pair.
        # Use q=z X0 Y, so X0+Y=1+q. For this chart the q argument
        # instead denotes the normalized polar coordinate w in (0,1).
        w=q
        X0=(1-Y)/(1-z*Y);q=z*X0*Y
        x=t*X0;y=t*Y
        v=t*t*q;e=(1-t)*(1-t*q);D=t*t*(1-q)**2
        h=t*(q+(1-q)*w)
        A=x-v;B=y-v;s=x+y
        M=A*(A+B)-2*v*e
        mu=(A*D-(s-2*h)*M)/(2*D)
        rr=(D-(s-2*h)**2)*(A*A*D-M*M)/(4*D*D)
        perm=pair+('34'if pair=='12'else '12')
        block=(v,X,A-X,h-v-X,y-h+X,e)
        weight=P([x*x*y*y])
        scale=Q(1)
    else:
        y=Y
        assert 1-t<y<1-t*q
        i,j=pair;ip=({'1','2'}-{i}).pop();jp=({'3','4'}-{j}).pop()
        perm=i+ip+j+jp
        a=z*X*y;b=X-v-a;c=y-e-a;d=1-y-X+a
        gram=4*a*d*b*c-(a*d+b*c-v*e)**2
        assert gram.degree()==2 and gram[0]==-v*v*y*y
        scale=-gram[2]
        mu=gram[1]/(2*scale)
        rr=mu**2+gram[0]/scale
        assert scale>0 and rr>0
        block=(v,a,b,c,d,e)
        weight=X**2*y*y
    s={order(perm[int(i)-1],perm[int(j)-1]):one*a for (i,j),a in zip(s4v3.pairs,block)}
    assert sum(s.values())==one
    labels={'s'+k:r for k,r in s.items()};labels['s56']=one
    x={i:sum(r for k,r in s.items()if i in k)for i in '1234'}
    labels.update({'t'+i:1-a for i,a in x.items()})
    labels.update({'h'+i+j:x[i]*x[j]-s[i+j]for i,j in s})
    return labels,mu,rr,weight,scale

def split(a,b):
    # For these coordinates the only quadratic h12 or h34 factors
    # split into linear factors with rational roots t,tq.
    poly,rem=divmod(a,b)
    for j,u in enumerate(poly.coeffs()):
        if u:yield None,j,u
    if not rem:return
    for f,n in b.factor()[1]:
        assert f.degree()==1
        pole=-f[0]/f[1]
        num=rem(X+pole);den=(b//f**n)(X+pole)*f[1]**n
        seq=[]
        for j in range(n):
            v=(num[j]-sum(den[j-k]*g for k,g in enumerate(seq)))/den[0]
            if v:yield pole,n-j,v
            seq.append(v)

def amplitudes(d,weight):
    powers=[[d['s'+k]**i for i in range(18)]for k in s4v3.pairs]
    @lru_cache(None)
    def term(exps):
        return prod((p[int(i)]for p,i in zip(powers,exps)if i),start=one)
    items=defaultdict(lambda:Q(0))
    for name,den,num in s4v3.blocks():
        N=weight*sum((term(m)*Q(a,b)for m,a,b in num),P())
        D=prod((d[k]**n for k,n in den.items()),start=one)
        def push(tag,coeff=1,n=one,f=one):
            for p,j,b in split(N*n,D*f):items[tag,p,j]+=coeff*b
        def log(a,b,coeff=1,n=one,f=one):
            push(('L',a),coeff,n,f);push(('L',b),-coeff,n,f)
        def product(a,b,c,h,coeff=1):
            for i,u in [(a,1),(b,-1)]:
                for j,w in [(c,1),(h,-1)]:
                    push(('P',)+tuple(sorted((i,j))),coeff*u*w)
        label,arg=name.split(':')
        A=arg.split(',')
        if label in ('mX','mY','mZ','i3m'):
            push((label,))
            continue
        a,b=A[:2];fa=d[a];fb=d[b]
        if label in ('l0','l1'):
            if not fb-fa:
                push(('1',),-1 if label=='l0'else Q(-1,2));continue
            if label=='l0':log(a,b,1,fb,fb-fa)
            else:
                log(a,b,1,fb**2,(fb-fa)**2);push(('1',),1,fb,fb-fa)
            continue
        m,k=A[2:]
        if label=='lsm1':
            push(('D',a,b));push(('D',m,k));push(('z2',),-1)
            product(a,b,m,k);continue
        assert label in ('lsm1_2mht','lsm1_2mh')
        push(('D',m,b),-1);push(('D',k,b),-1)
        product(a,b,a,b,Q(-1,2));product(a,m,a,k,Q(1,2))
        if label=='lsm1_2mh':
            push(('i3m',),Q(1,2),fa-d[m]-d[k])
            push(('i3m',),1,d[m]*d[k],fb)
    return {k:v for k,v in items.items()if v}
def logabs(x):
    return x.log() if x[0]>0 else (-x).log()
def real_li(x):
    # Taylor jet of Re Li2(x), including the regular power series at zero.
    if x[0].contains(0):
        p=x;s=Jet([])
        for n in range(1,ctx.cap+1):
            s+=p/(n*n)
            p*=x
        return s
    val=acb(x[0]).polylog(2).real
    return val-(logabs(1-x)*x.derivative()/x).integral()
def direct_li(x):return acb(x).polylog(2).real
def triangle(v,e):
    v=R(v);e=R(e)
    D=((1-v-e)**2-4*v*e).sqrt()
    a=(1+v-e+D)/2;b=v/a
    I=-(2*(direct_li(a)-direct_li(b))+v.log()*((1-a)/(1-b)).log())/D
    # From the three exact Feynman parameter identities of s4v3.
    M=__import__('flint').arb_mat
    r=M([[1,1,1],[e,v-1,-e],[e-1,v,-v]]).solve(M([[-I],[v.log()],[e.log()]]))
    return dict(i3m=I,mX=r[0,0],mY=r[1,0],mZ=r[2,0])

class Integrator:
    def __init__(self,d,mu,rr):
        self.mu=R(mu);self.sr=R(rr).sqrt()
        self.tri=triangle(d['s12'][0],d['s34'][0])
        self.tri.update({'1':R(1),'z2':R(2).zeta()})
        self.ends={}
        for k,X0 in d.items():
            if X0.degree()>1:continue
            a=R(X0[0])+R(X0[1])*self.mu
            b=R(X0[1])*self.sr
            if a-b<=0 or a+b<=0:continue
            self.ends[k]=(a+b,a-b)
        self.poisson=lru_cache(None)(self._poisson)
        self.mean=lru_cache(None)(self._mean)
    def _poisson(self,p):
        if p is None:return Jet([0,1]),Jet([1])
        t=(Jet([R(p),1])-self.mu)/self.sr
        H=(t*t-1).sqrt()*(1 if t[0]>0 else -1)
        return (t+H).inv(),-H.inv()/self.sr
    def _mean(self,tag,p):
        s,f=self.poisson(p)
        if len(tag)==1:return Jet([self.tri[tag[0]]])*f
        def logarg(k):
            pos,neg=self.ends[k]
            a=pos.sqrt();b=neg.sqrt()
            return 2*(((1+s)*a+(1-s)*b)/2).log(),(b-a)/(a+b)
        m=tag[0]
        if m=='L':return f*logarg(tag[1])[0]
        if m=='P':
            A,u=logarg(tag[1]);B,v=logarg(tag[2])
            a=(u-s)/(1-u*s);b=(v-s)/(1-v*s)
            return f*(A*B+2*(real_li(a*b)-real_li(-s*a)-real_li(-s*b)+real_li(s*s)))
        assert m=='D'
        a,b=self.ends[tag[1]];c,d=self.ends[tag[2]]
        if (b*c-a*d).contains(0):return f*direct_li(1-a/c)
        h0=(d/c).sqrt();h1=(b/a).sqrt()
        w=(1+s)/(1-s)
        def integ(root):
            ell=((h1-root)/(h0-root)).log()
            g=abs(h0-root)
            return (ell**2/2+(g/(w+h0)).log()*ell
                   +real_li(-(w+root)/(h1-root))-real_li(-(w+root)/(h0-root)))
        H=-real_li((h0-h1)/(h0+w))+integ(-h0)
        # Ratio (1-A/B) never changes sign for the physical box arguments.
        if not (a-c).contains(0):
            D=((b-d)/(a-c)).sqrt()
            H-=integ(D)+integ(-D)
        return f*(direct_li(1-a/c)-2*H)
    def moment(self,k,p,n):
        M=self.mean(k,p)
        if p is not None:return M[n-1]
        total=R(0)
        for j in range(n+1):
            a=R(0)
            for i in range(j+1):
                m=abs(2*i-j)
                a+=comb(j,i)*M[m]/(2 if m else 1)
            total+=a*comb(n,j)*self.mu**(n-j)*(self.sr/2)**j
        return total

def project(pair,z,t,q,Y,dps=95,detail=False,regulator=0):
    ctx.dps=dps
    d,mu,rr,weight,scale=point_chart(pair,z,t,q,Y)
    if regulator:
        # Common and invariant under all permutations. This multiplies
        # the complete ordered interference, not individual loop functions.
        assert isinstance(regulator,int) and regulator>0
        for h,V in d.items():
            if h!='s56':weight*=(1-(1-V)**regulator)**2
    vals=amplitudes(d,weight)
    ctx.cap=max([n+3 for k,p,n in vals]+[4])
    A=Integrator(d,mu,rr)
    s=sum((v*A.moment(k,p,n)for (k,p,n),v in vals.items()),R(0))/R(scale).sqrt()
    if not s.is_finite():
        bad=[(k,str(p),n)for k,p,n in vals if not A.moment(k,p,n).is_finite()]
        raise ArithmeticError(bad)
    if detail:return s,len(vals),ctx.cap
    return s
if __name__=='__main__':
    for ij in s4v3.pairs:
        st=time.perf_counter()
        y=Q(3,5) if ij not in ('12','34') else Q(2,5)
        print(ij,project(ij,Q(1,2),Q(16,25),Q(9,50),y,detail=True),time.perf_counter()-st,flush=True)
