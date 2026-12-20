"""Spectator-mass moments for four-particle EEC at fixed angle.

The 17 UV groups free of three-particle masses 7 and 11. All series carry
b = -epsilon and use ordinary (not factorial-scaled) power coefficients.
The integrand is the unaltered colour table results/v20_UV.jsonl.gz.
"""
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from math import comb, log, ceil
from flint import arb as R, arb_series as Jet, fmpq as Q, ctx
import gzip, json

root = Path(__file__).resolve().parents[1]
edges = 3, 5, 9, 6, 10, 12

def uv():
    with gzip.open(root/'results/v20_UV.jsonl.gz','rt',encoding='utf8') as fp:
        return [json.loads(row) for row in fp]

def cold(e):
    return not set(e).intersection({7,11})

@lru_cache(None)
def split(p,q):
    """u**p (1-u)**q -> (integer power, reverse u, coefficient)."""
    if p<0 and q<0:
        assert p==q==-1
        return ((-1,False,1),(-1,True,1))
    if q<p:
        return tuple((k,not flip,w) for k,flip,w in split(q,p))
    return tuple((p+i,False,(-1)**i*comb(q,i)) for i in range(q+1))

def pow_ratio(x,j):
    """(x)_j with negative j allowed, before Laurent expansion."""
    ans=Jet([1])
    for k in range(abs(j)):
        ans=ans*(x+k) if j>0 else ans/(x-1-k)
    return ans

class Mass:
    """Angular and mass moments. Set ctx.cap=4 and sufficient dps first."""
    def __init__(self,z,N,b0=0,certify=False):
        self.z=R(z)
        self.H=1-self.z
        self.b=Jet([R(b0),1])
        self.N=N
        self.h=1+self.b
        self.origin=self.b[0].is_zero()
        self.certify=certify
        if certify:
            assert self.z==R(1)/2 and self.origin and ctx.cap==4 and N>=16
        self.outer=self.b if self.origin else Jet([1])
        # Inner series evaluate the single seed of each recurrence.
        q=max(float(self.z),float(self.z/(2-self.z)))
        self.L=ceil((ctx.dps+15)*log(10)/(-log(q)))+5
        if certify:
            # Cauchy bounds on |b|=1/16 for both kinds of seed series.
            self.L=max(128,self.L)
            r=16**3*3*(self.L+6)**5/R(2)**self.L
            self.seed_error=Jet([R(0,r)]*4)
        self.pref=((self.b*((self.z*self.H).log()-2*R.const_euler())).exp()
                   /(2*self.h*(2*self.h).gamma()))
        for k in ('polar','F','kernel','gauss','moments','block'):
            setattr(self,k,lru_cache(None)(getattr(self,k)))

    def polar(self,p,q,rev):
        """outer * E[u^p v^q]. Output powers of m, b*m-log, D and F label."""
        b=self.b
        h=self.h
        H=self.H
        if p<0 and q<0:
            assert p==q==-1
            K=2*(1+2*b)
            if not self.origin:
                K=K/b
            if rev:
                return [(0,0,1,1,K/H)]
            L=(1+b).gamma()*(1-b).gamma()*(b*(self.z/H).log()).exp()/self.z
            return [(0,0,1,2,K*b/((b-1)*H)),(-1,1,1,0,K*L)]
        # Scale before dividing by b at non-positive integer shifts.
        K=Jet([1]) if self.origin and min(p,q)<0 else self.outer
        for f,n in [(h,p),(h,q)]:
            for j in range(abs(n)):
                if self.origin and n<0 and j==0:
                    continue
                K=K*(f+j) if n>0 else K/(f-j-1)
        K=K/pow_ratio(2*h,p+q) if p+q>=0 else K
        if p+q<0:
            for j in range(-p-q):
                K*=2*h-j-1
        upper=min(k for k in (p,q) if k>=0)
        out=[]
        for j in range(upper+1):
            for i in range(j+1) if rev else (j,):
                out.append((0,0,-i,0,K*(H**i)*(comb(j,i)*(-1)**i if rev else 1)))
            K=K*(j-p)*(j-q)/((h+j)*(j+1))
        return out

    def F(self,label):
        """Taylor coefficients in r=1-2m, Euler-F on the negative axis."""
        if not label:
            return [Jet([1])]+[Jet([0])]*self.N
        a=self.b if label==1 else 1-self.b
        v=self.z/(2-self.z)
        term=Jet([1-v])
        seed=term
        for k in range(1,self.L+1):
            term=term*(k*v)/(a+k)
            seed+=term
        if self.certify:
            seed+=self.seed_error
        sol=[seed]
        c=a*(1-v)
        for n in range(self.N):
            sol.append(((n+a)*sol[-1]-c)/(n+1))
            c*=v
        return sol

    def kernel(self,p,s,label):
        f=self.F(label).copy()
        for power,u,v in ((p,1-self.z/2,self.z/(2-self.z)),
                          (-s,self.H+R(1)/2,1/(3-2*self.z))):
            for _ in range(abs(power)):
                if power<0:
                    for j in range(1,self.N+1):
                        f[j]+=v*f[j-1]
                else:
                    for j in range(self.N,0,-1):
                        f[j]-=v*f[j-1]
            f=[x*u**power for x in f]
        # A finite shift after truncation in r. Never sum the raw m series.
        for k in range(self.N,0,-1):
            for i in range(k-1,self.N):
                f[i]+=f[i+1]
        return [x*((-2)**j) for j,x in enumerate(f)]

    def gauss(self,A,slope):
        """G_j = 2F1(a,a;j+slope*b;z) / Gamma(j+slope*b)."""
        a=A+2*self.b
        z=self.z
        upper=self.N+20
        def seed(j):
            c=j+slope*self.b
            t=Jet([1])
            val=t
            for i in range(self.L):
                t=t*((a+i)**2)*z/((i+1)*(c+i))
                val+=t
            if self.certify:
                val+=self.seed_error
            return val*c.rgamma()
        g={upper:seed(upper),upper+1:seed(upper+1)}
        for j in range(upper,0,-1):
            c=j+slope*self.b
            g[j-1]=((c-1-(2*c-2*a-1)*z)*g[j]+z*(c-a)**2*g[j+1])/self.H
        return g

    def moments(self,A,C,D,slope,Rx):
        """outer times the ordinary mass moments. D can be non-positive."""
        assert A>=1 and C>=1 and C+D-Rx>=1,(A,C,D,slope,Rx)
        a=A+2*self.b
        c=C+2*self.b
        d=D+slope*self.b
        g=self.gauss(A,4+slope)
        j0=A+C+D-Rx
        L=max(0,1-D)
        gamma=(Q(1,slope) if self.origin and L else self.outer)*(d+L).gamma()
        for i in range(L):
            if D+i==0 and self.origin:
                continue
            gamma=gamma/(d+i)
        ans=[]
        fixed=a.gamma()*c.gamma()
        for i in range(self.N+1):
            ans.append(fixed*gamma*g[j0+i]/pow_ratio(c+d+i-Rx,Rx))
            gamma*=d+i
        return ans

    def block(self,A,C,D,slope,Rx,p,s,label):
        X=self.moments(A,C,D,slope,Rx)
        Y=self.kernel(p,s,label)
        return sum((x*y for x,y in zip(X,Y)),Jet([0]))

    def terms(self,e,t):
        """Individual UV monomial mapped to analytic building blocks."""
        a,p,q,r,s,f=[int(t[i])-e.count(mask) for i,mask in enumerate(edges)]
        P,Qy=p+q,r+s
        X,Y=e.count(14),e.count(13)
        if X and Y:
            assert X==Y==1
            options=((P,Qy,0,1,self.z),(P,Qy,1,1,self.H),(Qy,P,1,1,self.H))
        else:
            options=((Qy,P,Y,0,1),) if Y else ((P,Qy,X,0,1),)
        for i,k1,u in split(p,q):
            for j,k2,v in split(r,s):
                for m,rate,l,label,fac in self.polar(i,j,k1^k2):
                    for M,N,Rx,extra,w in options:
                        block=(3+a+M,3+a+N,1+f+m,1+rate,Rx,M+l,extra,label)
                        yield block, fac*(u*v*w*self.z**a)

    def group(self,e,T):
        assert cold(e)
        W=defaultdict(lambda:Jet([0]))
        for c,j,t,n,d in T:
            for key,val in self.terms(e,t):
                W[c,key]+=Q(n,d)*val*self.b**j
        Y=[Jet([0]) for _ in range(3)]
        for (c,key),coef in W.items():
            if coef:
                Y[c]+=coef*self.block(*key)
        return [x*self.pref for x in Y]

def outer_error(N):
    """Uniform bound on each of the four Laurent coefficients, all cold terms.
    Applies at z=1/2 for the checked original table only."""
    return R(10)**29*(N+2)**2*(R(5)/9)**(N+1)

def calculate(z='0.5',N=64,dps=96,b0=0,certify=False):
    with ctx.workdps(dps):
        engine=Mass(z,N,b0,certify)
        out={i:engine.group(e,T) for i,(e,T) in enumerate(uv()) if cold(e)}
        total=[sum(t) for t in zip(*out.values())]
        if certify:
            delta=Jet([R(0,outer_error(N))]*4)
            out={i:[x+delta for x in row] for i,row in out.items()}
            total=[x+delta for x in total]
        return total,out

if __name__=='__main__':
    import sys,time
    ctx.cap=4
    st=time.perf_counter()
    ans,rows=calculate(*[f(x) for f,x in zip((str,int,int,str),sys.argv[1:])])
    print('elapsed',time.perf_counter()-st)
    for a in ans:
        print([a[k].str(35) for k in range(ctx.cap)])
