"""Real 1-loop jet integrals with a single internal pair and one energy complement."""
from v20rvjet_scalar import *
from v20rv_fuchs import Sys,C,Mat,eye,half,ctx,B,gauss
from v20rv_run import point
from flint import arb
from functools import lru_cache
from math import comb
from pathlib import Path

simple=((0,3),(0,1,3),(0,7),(0,7,15))
def eligible(E,N):
    return N in simple and not set(E)-{3,7,9,10,11,12}
@lru_cache(None)
def data():
    q=[]
    for c,E,N,T in rows():
        if not eligible(E,N):continue
        connected=int(any(u>=8 for u in E+N))
        for key,d,v in lower(E,N,T):q.append((c,connected,N,key,d,v))
    return q

def sum_monomials(b,subset=None):
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    @lru_cache(None)
    def spin(N,A,nu,eta):
        # If last mask 15, eikonal L(alpha)=alpha_0.
        assert N!= (0,7,15) or len(eta)==1
        g=A-b
        p=nu[0]+1-g-sum(v+1 for v in eta)
        q=nu[-1]+1-g
        r=nu[1]+1 if len(nu)==3 else 0
        w=g.gamma()*p.gamma()*q.gamma()*(p+q+r).rgamma()
        return w*C(r).gamma() if r else w
    for c,connected,N,(core,k,P,Z,A,nu,eta),d,v in data():
        if subset and not subset(c,connected,N):continue
        p,q,w=core;x,y,r=P
        assert min(q,w)>=0 and Z[0]==Z[1]==0
        weight=(4+2*b)**d*v*spin(N,A,nu,eta)
        pair=N[-1]==3
        if pair:p-=A
        else:k+=A
        x+=p+q;y+=p+w;r+=q+w
        # Measure (0,1), (0,2), or (1,2). Keep (0,1) as the reference angle.
        for j in range(3):
            a=x+int(j!=2);d0=y+int(j!=1);e0=r+int(j!=0)
            if j==2:a,d0=d0,a
            f,g=(w,q)if j==2 else (q,w)
            # E^g=(F-xy-xrD)^g/(yr)^g
            for l in range(g+1):
                kk=k-l
                if pair and kk<=0:continue
                for o in range(g-l+1):
                    s=g-l-o
                    u=a+o+s;v0=d0+o-g;r0=e0+s-g
                    m=-f-s
                    key=(u,v0,r0,Z[2],kk,m,int(j!=0),int(pair))
                    out[key][c,connected,N]+=weight*((-1)**(o+s)*comb(g,l)*comb(g-l,o))
    return out

def kron(A,B):
    return Mat([[r*t for r in row for t in S]for row in A.tolist()for S in B.tolist()])
def product_sys(U,V):
    I=eye(U.A.nrows());J=eye(V.A.nrows())
    return Sys(kron(U.A,J)+kron(I,V.A),kron(U.B,J)+kron(I,V.B),kron(U.v,V.v))

def evaluator(b,N):
    h=1+b
    @lru_cache(None)
    def ang(kk,m0,j,pair):
        k=kk-(1-pair)*b
        m=m0+3*j*b
        d=h-m-k
        w=(-d).gamma()*(h-m).gamma()*h.rgamma()*k.rgamma()
        return w,gauss(h-m,-d,h)
    def evaluate(key):
        x,y,r,w,kk,m0,j,pair=key
        k=kk-(1-pair)*b
        m=m0+3*j*b
        g=h-m-k
        X=2*h+x+pair*b
        Y=2*h+y+pair*b+g
        R=2*h+r-k-g
        V=g
        W=-w-k-g
        P=X+R+V;Q0=X+Y+W
        scale,U=ang(kk,m0,j,pair)
        Y0=gauss(X+R+W,P,P+Q0).flip()
        M=product_sys(U,Y0)
        delta=half**(N//2)
        return scale*B(P,Q0)*M.beta(R+delta,X+delta,N)
    return evaluate
def norm(b):
    h=1+b
    return (-3*arb.const_euler()*b).exp()*(b*C.pi()).cos()*h.rgamma()/(2*h)
def solve(b,N=100,subset=None):
    f=evaluator(b,N)
    out=defaultdict(lambda:C(0))
    T=sum_monomials(b,subset)
    for key,rows0 in T.items():
        try:w=f(key)
        except Exception:
            print('failed',key,flush=True)
            raise
        assert w.is_finite(),key
        for name,z in rows0.items():out[name]+=z*w
    return {k:v*norm(b)for k,v in out.items()}
if __name__=='__main__':
    ctx.prec=248;b=C('.024')
    print('terms',len(data()),len(sum_monomials(b)),flush=True)
    for n in [74,112]:
        t=time.time()
        V=solve(b,n)
        print('time',time.time()-t,flush=True)
        for k,w in sorted(V.items()):print(k,w.str(16),flush=True)

