"""Exact measurement-ray moments for the ordered colour, including coincident poles."""
from functools import lru_cache
from mpmath import mp

def base_jet(y,n,kind='unit',alpha=1):
    """First n Taylor coefficients of the scalar divided-difference kernel."""
    if n<=0:return []
    b=[mp.log1p(y)-mp.log1p(-y)]
    for i in range(1,n+1):
        b.append(((-1)**(i+1)/(1+y)**i+1/(1-y)**i)/i)
    if kind=='unit':
        return b[:n]
    if kind=='log':
        return [-mp.fsum(b[j]*b[i-j]for j in range(i+1))/2 for i in range(n)]
    assert kind=='log1p'and alpha>0
    a=mp.mpf(alpha)
    c=1+y-a*(1-y)
    val=mp.polylog(2,c/(1+y))-mp.polylog(2,1-a)
    if n==1:return [val]
    if abs(c)<mp.mpf('.01') and abs(c)>mp.eps*10*(1+a):
        # No division by a small c when the expansion point is close to
        # the removable dilogarithm singularity alpha*(1-y)/(1+y)=1.
        return mp.taylor(lambda t:mp.polylog(2,1-a*(1-t)/(1+t))-mp.polylog(2,1-a),y,n-1)
    r=(1+y)*c
    s=c+(1+y)*(1+a)
    t=1+a
    # Derivative is 2a (B-log a) / ((1+y)*(1+y-a*(1-y))).
    b[0]-=mp.log(a)
    off=int(abs(c)<=mp.eps*10*(1+a))
    d=[r,s,t,mp.zero][off:]
    coef=[]
    for k in range(n-1):
        q=2*a*b[k+off]
        if k:q-=d[1]*coef[-1]
        if k>1:q-=d[2]*coef[-2]
        coef.append(q/d[0])
    return [val]+[a/(j+1)for j,a in enumerate(coef)]

def moments(nodes,degree,kind='unit',alpha=1):
    """Integrals of x^k w(x)/prod(1+y_j*x) on [-1,1], 0<=k<=degree.
    The weights are 1, log(lambda), or log(1+alpha*lambda), lambda=(1+x)/(1-x).
    Additional zero knots just multiply the denominator by 1.
    """
    y=sorted([mp.mpf(v)for v in nodes]+[mp.zero]*max(0,degree+2-len(nodes)))
    assert all(abs(t)<1 for t in y)
    N=len(y)
    jet={v:base_jet(v,y.count(v),kind,alpha)for v in set(y)}
    level=[jet[t][0]for t in y]
    tail=[level[-1]]
    for k in range(1,N):
        level=[jet[y[i]][k] if y[i]==y[i+k] else
               (level[i+1]-level[i])/(y[i+k]-y[i]) for i in range(N-k)]
        tail.append(level[-1])
    tail.reverse()
    m=[mp.zero]*(degree+1)
    for power in range(N-1):
        k=N-2-power
        if k<=degree:m[k]=(-1)**k*tail[0]
        if k:tail=[a*b+c for a,b,c in zip(y,tail,tail[1:]+[mp.zero])]
    return m

def gaussian(nodes):
    """A positive exact rule for polynomial numerators up to degree len(nodes)-2."""
    n=max(1,len(nodes)//2)
    m=moments(nodes,2*n-1)
    H=mp.matrix([[m[i+j]for i in range(n)]for j in range(n)])
    J=mp.matrix([[m[i+j+1]for i in range(n)]for j in range(n)])
    L=mp.cholesky(H)
    B=L**-1
    C=B*J*B.T
    vals,vecs=mp.eigsy((C+C.T)/2)
    assert all(-1<x<1 for x in vals)
    # Convert weights back to the original rational integrand.
    w=[m[0]*vecs[0,j]**2*mp.fprod(1+y*vals[j]for y in nodes)for j in range(n)]
    return list(vals),w

def integrated(nodes,poly,kind='unit',alpha=1):
    mu=moments(nodes,len(poly)-1,kind,alpha)
    return mp.fsum(v*w for v,w in zip(poly,mu))


@lru_cache(None)
def tree_envelope():
    """Worst energy growth and massive propagators in the original 438 blocks."""
    from v20np5fa_kernels import archive
    from collections import Counter
    order=(0,4,1,2,3)
    top=[0]*5
    ex=Counter()
    _,rows=archive()
    for den,num in rows:
        d=Counter()
        for key,k in den:
            if len(key)>2:
                block=tuple(sorted(order[int(j)-1]for j in key))
                d[block]+=int(k)
        ex|=d
        for _,poly in num:
            for l,j in enumerate(order):
                mark=str(l+1)
                val=2+sum(int(k)for key,k in poly if mark in key)-sum(int(k)for key,k in den if mark in key)
                top[j]=max(top[j],val)
    return top,dict(ex)

class Ray:
    """m,n fixed at (1,0),(0,1). All other spinors and energies are independent of x."""
    def __init__(self,z,m,n,p,q,e,det=None):
        from itertools import combinations
        self.m=m;self.n=n
        self.p=p=[mp.mpc(i)for i in p]
        self.q=q=[mp.mpc(i)for i in q]
        self.e=e=[mp.mpf(i)for i in e]
        assert p[m]==q[n]==1 and p[n]==q[m]==0
        N=len(e)
        self.rest=[i for i in range(N) if i!=m and i!=n]
        if det is None:
            det={(i,j):p[i]*q[j]-p[j]*q[i]for i,j in combinations(range(N),2)}
        self.d2={(i,j):abs(mp.mpc(det[i,j]))**2 for i,j in combinations(range(N),2)}
        U,V,W=self.block(self.rest)
        self.U,self.V,self.W=U,V,W
        self.z=z=mp.mpf(z)
        self.delta=z-W/(U*V)
        assert self.delta>0 and 0<z<1
        self.A=A=1+self.delta/(1-z)
        self.g=g=(A-1)/(A+1)
        self.a=V*(A-1)/2
        self.b=U*g
        self.H=z*U*V*A
    def block(self,idx):
        from itertools import combinations
        rest=[i for i in self.rest if i in idx]
        U=mp.fsum(self.e[j]*abs(self.q[j])**2 for j in rest)
        V=mp.fsum(self.e[j]*abs(self.p[j])**2 for j in rest)
        W=mp.fsum(self.e[i]*self.e[j]*self.d2[i,j]for i,j in combinations(rest,2))
        return U,V,W
    def energies(self,x):
        a=list(self.e)
        a[self.m]=self.a*(1+x)
        a[self.n]=self.b*(1-x)/(1+self.g*x)
        return a
    def jac(self,x):
        return self.g/(1+self.g*x)
    def poles(self,idx):
        U,V,W=self.block(idx)
        M=self.m in idx
        N=self.n in idx
        if M and N:
            c0=W+self.a*U+self.b*V+self.a*self.b
            c1=self.g*W+(1+self.g)*self.a*U-self.b*V
            c2=self.a*self.g*(U-self.U)
            assert c2<=0 and c0>0
            h=mp.sqrt(c1*c1-4*c0*c2)
            return [(c1+h)/(2*c0),(c1-h)/(2*c0)]
        if M:return [self.a*U/(W+self.a*U)]
        if N:return [(self.g*W-self.b*V)/(W+self.b*V)]
        return []
    def knots(self):
        if len(self.e)==5:bounds,ex=tree_envelope()
        elif len(self.e)==4:bounds,ex=[6]*4,{(0,1,2):2,(1,2,3):2}
        else:
            assert len(self.e)==3
            bounds,ex=[3]*3,{}
        y=[mp.zero]*(bounds[self.m]+1)+[self.g]*(bounds[self.n]+1)
        for block,k in ex.items():
            y+=self.poles(block)*k
        return sorted(y)
    def quadrature(self):
        x,w=gaussian(self.knots())
        return [(self.energies(t),u*self.jac(t))for t,u in zip(x,w)]

