"""Repeated external masses on the crossed RR four-leg faces.
Integrate the energy derivative at fixed q before reducing the two-beam system.
"""
import sys
from collections import defaultdict
from functools import lru_cache
from math import prod
from flint import fmpq_mpoly_ctx as Ctx,fmpq as Q
from v20rftwin import (results,folder,batches,center,log,label,save_step,load_step,
                       cancel)
from v20jettwin_107rational import Double,convert
from v20jettwin_107reduce import Level

M=Ctx.get(('X','u','v','b'))
x,u,v,b=M.gens()
c=1-x;w=1-u-v;y=u+v-u*v-x;z=(u-x)*(x-v)
P=x*w+u*v;R=u+v-x;F=(1-u)*(1-v)
atoms=(c,w,z,u*v,P,R,F)
def zero():return M.constant(0)
def expand(d):return prod((a**i for i,a in zip(d,atoms)if i),start=M.constant(1))

def raw(N,terms):
    ring=Ctx.get(('X','u','v','p','d','L','R','b'))
    x,u,v,p,d,l,r,b=ring.gens()
    w=1-u-v;c=1-x
    y=u+v-u*v-x;z=(u-x)*(x-v)
    P=x*w+u*v;Qp=u+v-x
    G=2*z*u*v*c**2
    a=-z**2;g=y*z;e=x*c*z
    f=-y**2;i=(x*y-2*z)*c;j=-(x*c)**2
    def bil(m,n):
        h,k,t=m;l,r,s=n
        return (a*h+g*k+e*t)*l+(g*h+f*k+i*t)*r+(e*h+i*k+j*t)*s
    A=(1,p,d)
    S=(P*l+c*Qp*r+w*c,P*l,c*Qp*r)
    mean=bil(A,S);var=bil(A,A)*bil(S,S);comp=(1-p-d)*G-mean
    ns=max(m[2]+m[3] for _,m,D in terms)
    L=max(D[0]+D[1]-1-sum(D) for _,m,D in terms)
    nsolve=center(mean,comp,var,G,b,ns)
    @lru_cache(None)
    def pre(D):
        a,f,i,j,k=D;g=-1-sum(D)
        assert min(a,f+1,i+1,j+1,k+2,a+f+1,i+j+1,g+N,L-a-f-g)>=0
        return l**a*(1-l)**(f+1)*r**(i+1)*(1-r)**(j+1)*P**(a+f+1)*Qp**(i+j+1)*w**(k+2)*z**(g+N)*c**(L-a-f-g)
    pairs=defaultdict(lambda:ring.constant(0))
    for (k,m,D),coef in terms.items():
        assert k==0
        pairs[m[2:]]+=pre(D)*ring.from_dict({(0,0,0,m[0],m[1],0,0,j):v for j,v in coef.items()})
    Z=sum((nsolve(i,j)*a for (i,j),a in pairs.items()),ring.constant(0))
    pre.cache_clear();nsolve.cache_clear()
    return Z,ns,L

def spectator(N,terms,Bm,cap):
    Z,ns,L=raw(N,terms)
    log('double raw',len(Z),ns,L)
    grouped=defaultdict(dict)
    for (a,d,f,m,n,i,j,k),z0 in Z.terms():
        if k<cap:grouped[int(m),int(n),int(i),int(j)][int(a),int(d),int(f),int(k)]=z0
    del Z
    b0=Bm.b
    D=prod((2*i+1+2*b0 for i in range(ns//2)),start=Bm.one)*2**ns
    h=max((k for m,n,i,j in grouped for l,k,t in Bm.avg(i,j)),default=0)
    @lru_cache(None)
    def pair(i,j):
        out=defaultdict(zero)
        for l,k,t in Bm.avg(i,j):
            assert l==0 or k==0
            a=M.from_dict({(0,0,0,r):v0 for r,v0 in enumerate((t/D).coeffs())if v0})
            # l=0,1,2 multiply 1,H(z'),H(1-z'), respectively.
            A=(z*w*u*v*c,u*v*c*P*R,z*w*P*R)[l]
            out[l]+=a*(u*v*c)**k*(P*R)**(h-k)*A
        return out
    out=defaultdict(zero)
    for key in list(grouped):
        m,n,i,j=key
        Z0=M.from_dict(grouped.pop(key))
        for l,a in pair(i,j).items():out[m,n,l]+=Z0*a
    pair.cache_clear()
    return (L+2*ns+1,3,ns+N+1,ns+1,1+h,1+h,0),{key:t%(b**cap) for key,t in out.items()if t}

def lower(d0,data,i,which,cap):
    """Lower E_{i+1} of beam X or Y on the fixed-X,Y,q sphere.
    Outside the differentiated part, hold 1/(1-X),1/(1-Y), X^(1+2b)
    Y^(1+2b) W^b in the reference measure. The polynomial variables
    representing x0,x1 are physical fractions, not fixed p,d.
    """
    Q0=b**cap
    if which=='X':
        extra=(1,1,0,0,0,1,0)
        H=c*w*R
        dlogs=(-x*w*R,-P*R,(c-x)*w*R,H,(c-x)*w*R,-z*w,-x*w*R)
        phase=(1+2*b)*H-b*P*R+x*w*R
        dA=z*w;dB=-u*v*c
        def gradient(a):
            t=u*(x-v)*(1-u)*a.derivative(1)+v*(u-x)*(1-v)*a.derivative(2)
            return H*x*a.derivative(0)+w*R*(t/(u-v))
    else:
        assert which=='Y'
        extra=(0,1,0,0,1,0,1)
        H=w*P*F
        dlogs=(0,-R*P*F,H,H,-z*w*F,H,-y*w*P)
        phase=(1+2*b)*H-b*R*P*F+y*w*P
        dA=z*w*F;dB=-u*v*c*F
        def gradient(a):
            t=u*(u-x)*a.derivative(1)+v*(x-v)*a.derivative(2)
            return H*(t/(u-v))
    common=sum(t*a for t,a in zip(d0,dlogs))-phase+(i-1)*H
    out=defaultdict(zero)
    # A and B act on H(z'),H(1-z') with the constant spectator as source.
    for (m,n,l),a in data.items():
        if not a:continue
        f=m if which=='X' else n
        out[m,n,l]+=a*(common-f*H)-gradient(a)
        if l==1:
            out[m,n,0]-=a*b*dA
            out[m,n,1]+=a*b*(dA-dB)
        if l==2:
            out[m,n,0]-=a*b*dB
            out[m,n,2]+=a*b*(dB-dA)
    return tuple(a+t for a,t in zip(d0,extra)),{k:(a/i)%Q0 for k,a in out.items()if a}

def pair_sum(N,batches0,Bm,cap):
    rows=[]
    for J,T in sorted(batches0.items()):
        d,data=spectator(N,T,Bm,cap)
        for k,which in ((13,'Y'),(14,'X')):
            for i in reversed(range(1,J.count(k))):d,data=lower(d,data,i,which,cap)
        rows.append((d,data))
        log('spectator',J,d,len(data),sum(len(v0)for v0 in data.values()))
    den=tuple(max(x)for x in zip(*(d for d,a in rows)))
    combined=defaultdict(zero)
    for d,a in rows:
        delta=expand(tuple(t-j for t,j in zip(den,d)))
        for k,t in a.items():combined[k]+=delta*t
    return den,{k:t for k,t in combined.items()if t}

def canonical(N,ci,batches0,cap=6):
    Bm=Double(cap)
    D,data=pair_sum(N,batches0,Bm,cap)
    ident=sorted(set((m,n)for m,n,l in data))
    den=defaultdict(lambda:[0,0,0])
    for m,n in ident:
        for g,i,j,k,_ in Bm.weights(m,n):
            den[g]=[max(a,d)for a,d in zip(den[g],[-i,-j,j])]
    @lru_cache(None)
    def beam(m,n):
        out=defaultdict(zero)
        for g,i,j,k,t in Bm.weights(m,n):
            e,f,g0=den[g]
            a=M.from_dict({(0,0,0,r):v0 for r,v0 in enumerate(t.coeffs())if v0})
            out[g]+=x**(i+e)*y**(j+f)*c**(g0-j)*(u*v)**k*a
        return out
    dC,dW,dZ,dU,dP,dR,dF=D
    AT=[x,c,y,u,v,1-u,1-v,w,u-x,x-v,P,R,u-v]
    for l in range(3):
        for g in range(7):
            poly=sum((data[m,n,l]*beam(m,n)[g] for m,n in ident
                      if g in beam(m,n) and (m,n,l)in data),zero())%(b**cap)
            if not poly:continue
            a,d,k=den[g]
            powers=[-a,-1-dC-k,-d,-dU,-dU,-1-dF,-1-dF,-dW,-dZ,-dZ,-dP,-dR,1 if g!=6 else 0]
            for i,o in enumerate(AT):poly,powers[i]=cancel(poly,powers[i],o)
            E,Y=convert(powers,poly)
            yield (ci,0,3*g+l),list(map(int,E)),[(tuple(map(int,t)),v0)for t,v0 in Y.terms()]
    beam.cache_clear()
    for method in (Bm.weights,Bm.beam,Bm.avg,Bm.gauss,Bm.gauss_u,Bm.shift0,Bm.moment):
        method.cache_clear()

class EarlyCancel(Level):
    """Cancel spurious powers before taking a common denominator across
    angular components. All divisions are exact and checked by Level.collect.
    """
    def collect(self,terms,clean=False):
        return super().collect(terms,clean=clean or len(terms)>1)
    def apart(self,p,Z):
        yield from super().apart(p,Z)
        if self.m==0 and len(Z)>10000:log('Taylor',len(Z))
    def ibp(self,C,root,n):
        v=super().ibp(C,root,n)
        if self.m==0 and (n<=-4 or n>=2):
            log('IBP',root,n,sum(len(a)for a in C.values()),sum(len(a)for a in v.values()))
        return v

def stage(N,ci,redo=False,custom=None):
    name=label(N,2,ci)
    W,counts=batches(N,2,ci) if custom is None else custom
    mm=next((m for m in (2,1,0)if not redo and (folder/f'{name}_{m}.jsonl.gz').exists()),None)
    if mm is None:
        rows=list(canonical(N,ci,W))
        mm=0
        save_step(name+'_0',rows)
    else:rows=list(load_step(name+'_'+str(mm)))
    for m in range(mm,2):
        log(name,m,len(rows),sum(len(z0)for key,p,z0 in rows))
        level=(EarlyCancel if m==0 else Level)(m,cap=6)
        rows=[((ci,0,l),list(map(int,p)),[(tuple(map(int,t)),v0)for t,v0 in z0.terms()])
              for l,p,z0 in level.run([(key[2],p,z0)for key,p,z0 in rows])]
        level.raised.cache_clear()
        save_step(name+'_'+str(m+1),rows)
    log(name,2,len(rows),sum(len(z0)for key,p,z0 in rows))
    return counts,rows

if __name__=='__main__':
    N=int(sys.argv[1])
    for ci in map(int,sys.argv[2:]):stage(N,ci)
