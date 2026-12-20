"""Local Frobenius coefficients of the quartet angular kernel.

All 13 masks with neither detector on masks 7/11, excluding the previous
eleven v20cl groups. The demonstration evaluates scalar masters, not the
full trace or outer three Euler averages. See derivations/v20master_general.md.
"""
from functools import lru_cache
from math import factorial,comb,prod,gamma
from collections import defaultdict
from v20master_rr import read,kind,root,Ring,Q
import json
import numpy as np
from scipy.special import roots_jacobi, beta

def poch(a,n):
    if n==0:return 1.
    if type(n) is int:
        if n>0:return prod(a+i for i in range(n))
        return 1/prod(a-i for i in range(1,1-n))
    if a<=0 and a==int(a):
        return 0.
    return gamma(a+n)/gamma(a)

def series_power(a,n):
    return poch(a,n)/factorial(n)

@lru_cache(None)
def unit(g,r,s,A,B):
    """3F2(g,r,s;A,B;1) by a convergent series for the real check points."""
    if not r or not s:return 1.
    assert A+B-g-r-s>5,(g,r,s,A,B)
    t=1.
    y=1.
    for k in range(800):
        t*= (g+k)*(r+k)*(s+k)/((k+1)*(A+k)*(B+k))
        y+=t
        if abs(t)<1.e-18*abs(y):return y
    if abs(t)>1.e-15*abs(y):raise ArithmeticError((g,r,s,A,B,t,y))
    return y

def mass(r,s,a,b,g):
    """Integral of u^(r-1)v^(s-1)/(U^a V^b (1+u+v)^g) /Gamma(r)Gamma(s)."""
    return (poch(a+g,-r)*poch(b+g,-s)*unit(g,r,s,a+g,b+g))

def diagonal(a,i,j,shift,n):
    if not shift:
        return poch(i,n)*poch(j,n)/poch(1-a,n)/factorial(n)
    return (gamma(-a)/gamma(a)*poch(i,a)*poch(j,a)*
            poch(i+a,n)*poch(j+a,n)/poch(1+a,n)/factorial(n))

class Kernel:
    def __init__(self,P,H,I,J,a,b,r,s,l,extra_u=0,extra_v=0):
        self.P=P
        self.H=H
        self.I=I
        self.J=J
        self.a=a
        self.b=b
        self.r=r
        self.s=s
        self.l=l
        self.extra_u=extra_u
        self.extra_v=extra_v

    def prefactor(self):
        return (beta(self.a,self.b)*poch(self.P,-sum(self.I))*poch(self.P,-sum(self.J)))

    def coefficients(self,N):
        """Return powers x^(sigma+k) before the removable common prefactor."""
        P,H,I,J,a,b,r,s,l=(self.P,self.H,self.I,self.J,self.a,self.b,self.r,self.s,self.l)
        A=sum(I)
        B=sum(J)
        out=defaultdict(lambda:[0.]*(N+1))
        for si,sj in ((0,0),(1,0),(0,1)):
            shift=si*a+sj*b
            D=[[diagonal(c,I[j],J[j],k,m) for m in range(N+1)]
               for j,(c,k) in enumerate(((a,si),(b,sj)))]
            for d in range(N+1):
                w=sum(D[0][i]*D[1][d-i] for i in range(d+1))
                if not w:continue
                p=shift+d
                w*=gamma(a+b)/gamma(a+b-p)
                for n in range(N+1-d):
                    y=n+p
                    w0=w*poch(A+p,n)*poch(B+p,n)/factorial(n)/poch(P,y)
                    if not w0:continue
                    for t in range(n+1):
                        j=n-t
                        f=(w0*comb(n,t)*(-1)**t*poch(l,t)*poch(H+y,-l-t)
                           *poch(r,j)*poch(s,j))
                        if not f:continue
                        for k in range(N-d-n+1):
                            g=H+y-l-t-k
                            z=f*series_power(P-A-B-p,k)
                            for m in range(N-d-n-k+1):
                                u=P-A+n+k+m-self.extra_u
                                z1=z*series_power(B+y,m)
                                if z1==0:continue
                                for v in range(N-d-n-k-m+1):
                                    Dv=P-B+n+k+v-self.extra_v
                                    z2=z1*series_power(A+y,v)
                                    if z2==0:continue
                                    piece=z2*mass(r+j,s+j,u,Dv,g)
                                    start=d+n+k+m+v
                                    for i in range(min(t,N-start)+1):
                                        out[shift][start+i]+=piece*comb(t,i)*(-1)**i
        return dict(out)

    def direct(self,x,n):
        """After summing the second Dirichlet distribution exactly."""
        P,H,I,J,a,b,r,s,l=(self.P,self.H,self.I,self.J,self.a,self.b,self.r,self.s,self.l)
        A=sum(I)
        B=sum(J)
        assert self.extra_u==self.extra_v==0
        assert min(r,s,l,*I,*J)>=0
        overlap=any(i and j for i,j in zip(I,J))
        dim=sum(bool(j) for j in (r,s,l,*I,overlap))
        dimensions=[]
        def nodes(p,q,k=n):
            if not p:return 0.
            z,w=roots_jacobi(k,q-1,p-1)
            shape=(1,)*len(dimensions)+(k,)+(1,)*(dim-len(dimensions)-1)
            dimensions.append(w.reshape(shape)/sum(w))
            return ((z+1)/2).reshape(shape)
        g=H-l
        u=nodes(r,P-A+g-r)
        v=nodes(s,P-B+g-s)
        t=nodes(l,H-l)
        R1=nodes(I[0],P-I[0],2*n if overlap else n)
        R2=(1-R1)*nodes(I[1],P-A)
        w=nodes(a,b,5*n) if overlap else .5
        U=1/(1-u)
        V=1/(1-v)
        S=U+V-1
        C=U*V-x*S
        base=((1-u*v)**(-g)*(C/(U*V))**(A+B-P)
              *(1-x/V)**(-A)*(1-x/U)**(-B))
        den=(U-x)*(V-x)
        D=x*C*(1-t)/(S*den)
        L=D-x*(1-x)/den
        f=(1-L*(R1+R2)+D*R1/w)**(-J[0])*(1-L*(R1+R2)+D*R2/(1-w))**(-J[1])
        total=base*f
        for W in dimensions:
            total=total*W
        return float(np.sum(total)*poch(H,-l)*poch(P-A+g,-r)*poch(P-B+g,-s))

@lru_cache(None)
def bridge(i):
    ring=Ring.get(('a2','a3','b2','b3','w','W','J','q','U','V'))
    a,d,y,z,w,W,J,q,U,V=ring.gens()
    A=U+w*a+W*d
    B=V+w*y+W*z
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1) if i==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(a-d)*J)*(B-q+sgn*v*q*(y-z)*J))]
    return [(t,al,s0,inv,hp,tuple(map(int,m)),v)for t,al,s0,inv,hp,poly in vec for m,v in poly.terms()]

@lru_cache(None)
def trace_blocks(e,m):
    """(kernel shifts, outer q/alpha/s powers, exact coefficient) for one monomial."""
    m=tuple(map(int,m))
    k,=[i for i,pos in enumerate((3,6,8,9)) for _ in range(m[pos])]
    f=e.count(3)-m[0]
    g=e.count(13)
    j=e.count(14)
    l=e.count(12)-m[7]
    powers=tuple(e.count(mask)-m[p] for mask,p in zip((5,9,6,10),(1,2,4,5)))
    assert f+g+j+l+sum(powers)==1
    out=[]
    for t,al,s0,inv,hp,L,v in bridge(k):
        v*=prod(poch(a,b) for a,b in zip(powers,L[:4]) if b)
        if not v:continue
        A,B,D,F=[a+b for a,b in zip(powers,L[:4])]
        p,r,O,u,ex,ey=L[4:]
        kernel=(t-f,O,(A,B),(D,F),p-A-D,r-B-F,g,j,l,ex,ey)
        outer=(-f,u,al,s0,inv,hp)
        out.append((kernel,outer,v))
    return out

def shifted(kernel,h):
    p,O,I,J,a,b,g,j,l,eu,ev=kernel
    return Kernel(2*h+1+p,h+O,I,J,h+a,h+b,g,j,l,eu,ev)

def inventory():
    info=[]
    for idx,e,T in read():
        if kind(e)!='mass13':continue
        keys=set()
        tally=0
        for c,n,m,a,d in T:
            V=trace_blocks(e,m)
            tally+=len(V)
            keys.update(k for k,t,p in V)
        info.append(dict(id=idx,records=len(T),expanded=tally,distinct=len(keys)))
    return info

def example(e,h):
    I=e.count(5),e.count(9)
    J=e.count(6),e.count(10)
    return Kernel(2*h+1-e.count(3),h,I,J,h-I[0]-J[0],h-I[1]-J[1],
                  e.count(13),e.count(14),e.count(12))

def check(h=4.375,x=.04,N=12,orders=(12,22)):
    rows=[]
    for idx,e,T in read():
        if kind(e)!='mass13':continue
        K=example(e,h)
        coef=K.coefficients(N)
        value=sum(sum(u*x**(s+j) for j,u in enumerate(q))for s,q in coef.items())
        regular=sum(u*x**j for j,u in enumerate(coef[0]))
        direct=[K.direct(x,n) for n in orders]
        errs=[abs(v/value-1) for v in direct]
        rows.append(dict(id=idx,masks=e,records=len(T),value=value,branch_shifts=sorted(coef),
                         relative_drop_branch=abs(regular/value-1),direct=direct,errors=errs))
        print(idx,errs,rows[-1]['relative_drop_branch'],flush=True)
    return dict(h=h,x=x,N=N,orders=orders,rows=rows,inventory=inventory(),
                scope='Scalar interior kernel of 13 families, before outer integration. Not physical traces.')

if __name__=='__main__':
    obj=check()
    (root/'results/v20master_general.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
