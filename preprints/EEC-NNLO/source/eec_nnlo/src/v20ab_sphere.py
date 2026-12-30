"""Exact D=4 two-body angular moments for the Abelian primary P^2.

An affine form (a,b,c) denotes a+b*t+c*v on the unobserved sphere.
The finite part of 1/t is taken with the dimensionless endpoint cut.
Only static direction labels are used to test linear dependence.
"""
from math import comb, factorial
from functools import lru_cache
from collections import Counter,defaultdict
from abrr_wick import matrix,TAU

def beta(a,b):
    return factorial(a-1)*factorial(b-1), factorial(a+b-1)

@lru_cache(None)
def traces():
    ds,ms,M=matrix(4)
    terms=defaultdict(Counter)
    for d,g in zip(ds,M):
        for j,row in enumerate(g):
            for m,coeff in zip(ms,row):
                if not coeff: continue
                d1,m1=list(d),list(m)
                for line,p in [(2,1),(5,2)]:
                    if d1.count(line)==2:
                        assert p in m1
                        d1.remove(line)
                        m1.remove(p)
                        coeff/=2
                assert int(coeff)==coeff
                terms[tuple(d1)][tuple(m1),j]+=int(coeff)
    return {d:[(m,j,c) for (m,j),c in g.items() if c] for d,g in terms.items()}

class Sphere:
    def __init__(self, lines, mean, vectors, sqrt, log):
        """lines[k] = (family, (a,b,c), lightlike). Family 0 = constant,
        1 = t, 2 = v, 3 = v + c0*t. vectors = tt,tv,vv spatial scalar products.
        mean = <t>,<v>. Ratio between each line and a family is arbitrary.
        """
        self.lines=lines
        self.mu=mean
        self.vectors=vectors
        self.sqrt=sqrt
        self.log=log
        self.memo={}
        self.cache={}
        self.origin={k:a+b*mean[0]+c*mean[1] for k,(f,(a,b,c),q) in lines.items()}
        self.det={k:0 if q else self.origin[k]**2-self.sp(l,l)
                  for k,(f,l,q) in lines.items()}
        self.t=(0,1,0);self.v=(0,0,1)
    def sp(self,l,m):
        _,b,c=l;_,p,q=m
        tt,tv,vv=self.vectors
        return b*p*tt+(b*q+c*p)*tv+c*q*vv
    def raw(self,i,j):
        # Pairings of isotropic moments, <n_{i1} ... n_{i2k}>=sum delta/(2k+1)!!
        T,V=self.mu
        tt,tv,vv=self.vectors
        ans=0
        for a in range(i+1):
            for b in range(j+1):
                if (a+b)%2: continue
                d=a+b
                den=factorial(d+1)//(2**(d//2)*factorial(d//2))
                p=0
                for r in range(a%2,min(a,b)+1,2):
                    t=(a-r)//2;v=(b-r)//2
                    count=(factorial(a)*factorial(b))//(2**(t+v)*factorial(t)*factorial(v)*factorial(r))
                    p+=count*tt**t*tv**r*vv**v
                ans+=comb(i,a)*comb(j,b)*T**(i-a)*V**(j-b)*p/den
        return ans
    def single(self,k,j):
        A=self.origin[k];d=self.det[k]
        if j==1:
            if self.lines[k][2]:return 0
            r=self.sqrt(self.sp(self.lines[k][1],self.lines[k][1]))
            return self.log((A+r)**2/d)/(2*r)
        assert j==2 and not self.lines[k][2]
        return 1/d
    def pair(self,k,j,l,h):
        # Reduce to scalar double pole by differentiating the constant terms.
        if self.lines[k][2] and self.lines[l][2]:
            assert h==j==1
            A=self.origin[k];B=self.origin[l]
            c=A*B-self.sp(self.lines[k][1],self.lines[l][1])
            return self.log(c/(2*A*B))/c
        if self.lines[l][2] or (h>j and not self.lines[k][2]):
            return self.pair(l,h,k,j)
        A=self.origin[k];B=self.origin[l];d=self.det[k];e=self.det[l]
        c=A*B-self.sp(self.lines[k][1],self.lines[l][1])
        if self.lines[k][2]:
            # L = scale*t (or scale*(1-t)), replace L by L+2*A*epsilon.
            assert j==1
            w=c/A
            f=self.log(w*w/e)
            return f/(2*c) if h==1 else ((f-2)/w+2*B/e)/(2*c)
        if hasattr(self.sqrt,'J'):return self.sqrt.J(A,B,c,d,e,j+h)
        g=c*c-d*e
        r=self.sqrt(g)
        J=self.log((c+r)**2/(d*e))/(2*r)
        if j==1:return J
        X=c*B-A*e;Y=c*A-B*d
        u=(B-c*A/d-X*J)/g
        if h==1:return -u
        assert j==h==2
        v=(A-c*B/e-Y*J)/g
        return (1-A*A/d-(c-A*B)*J-X*v-2*Y*u)/g
    def projected(self,k,j,n,v):
        # Average P^n on circles with fixed L and integrate L^{-j}.
        if n==0:return self.single(k,j)
        l=self.lines[k][1]
        A=self.origin[k]
        p=self.v if v else self.t
        R=self.sp(l,l)
        C=self.sp(l,p)/R
        U=self.mu[int(v)]-C*A
        W=self.sp(p,p)-C*C*R
        # conditional P = U + C*L + sqrt(W*(1-(L-A)^2/R))*cos(phi)
        def moment(e):
            if e>=0:
                return sum(comb(e,r)*A**(e-r)*R**(r//2)/(r+1) for r in range(0,e+1,2))
            return self.single(k,-e)
        ans=0
        for r in range(n//2+1):
            h=comb(n,2*r)*comb(2*r,r)*W**r/(4**r)
            for i in range(n-2*r+1):
                a=comb(n-2*r,i)*U**(n-2*r-i)*C**i
                for b in range(r+1):
                    q=(-1)**b*comb(r,b)/R**b
                    for w in range(2*b+1):
                        ans+=h*a*q*comb(2*b,w)*(-A)**(2*b-w)*moment(i+w-j)
        return ans
    def get(self,ds,i=0,j=0):
        key=ds,i,j
        if key not in self.memo:self.memo[key]=self._eval(ds,i,j)
        return self.memo[key]
    def _eval(self,ds,i,j):
        if not ds:return self.raw(i,j)
        def omit(k):
            a=list(ds);a.remove(k);return tuple(a)
        def M(k,I=i,J=j):return self.get(omit(k) if k else ds,I,J)
        fams={}
        for k in dict.fromkeys(ds):
            f,(a,b,c),q=self.lines[k]
            if not f:return M(k)/a
            if f in fams:
                l=fams[f];A,B,C=self.lines[l][1]
                u,v=(b,B) if f==1 else (c,C)
                return (v*M(k)-u*M(l))/(v*a-u*A)
            fams[f]=k
        if len(fams)==1:
            f,k=next(iter(fams.items()))
            a,b,c=self.lines[k][1]
            if f==1 and i:return (M(k,i-1,j)-a*M(None,i-1,j))/b
            if f!=1 and j:
                ans=M(k,i,j-1)-a*M(None,i,j-1)
                if f==3:ans-=b*M(None,i+1,j-1)
                return ans/c
            return self.projected(k,len(ds),i+j,f==1)
        k,l,*rest=fams.values()
        a,b,c=self.lines[k][1];A,B,C=self.lines[l][1]
        det=b*C-c*B
        if i+j:
            I=i-int(bool(i));J=j-int(not i)
            u,v=(C,-c) if i else (-B,b)
            return (u*(M(k,I,J)-a*M(None,I,J))+v*(M(l,I,J)-A*M(None,I,J)))/det
        if rest:
            r,=rest;D,E,F=self.lines[r][1]
            u=C*E-B*F;v=b*F-c*E
            return (det*M(r)-u*M(k)-v*M(l))/(det*D-u*a-v*A)
        return self.pair(k,ds.count(k),l,ds.count(l))
