"""Four-cycle sector in the analytic z^(3b) projection."""
from v20rfcycles import data
from v20rfour import degree
from v20cycle import Cycle,Expr
from v20jfull_face import *
from v20rffin import gam
from v20rfpush import run as fastpush
from v20rfguard import guard
from v20jfull_energy import project as projectJ
from v20star import rise
from time import monotonic
import sys

def small(poly):
    return {x:Poly(v.coeffs())for x,v in poly.items()if v}

class TCycle(Cycle):
    def __init__(self,I,J,extra):
        assert not J or set(J)=={13}
        self.extra=extra
        super().__init__(I,J[:1])
        self.J=J
        self.active=(2,6,4,0,7,3,8)
        x,y,r,s,u,v,t,a,d=ring().gens()[:9]
        H=1+t+a*(1+r)
        q,w=self.K.product([(d,1),(1+t,2),(1+x,1),(1+a,1),(r,1),(x,-1),(H,-2)])
        self.beta=Expr({w:Rat([q])})
    def derivative(self,X,j,k):
        t=Rat([0,1]);h=1+t
        M=[X[2]+1+2*t,X[3]+1+2*t,h-self.n,-5-self.extra-8*t,Rat([-len(self.J)])]
        A={(0,0,0,self.extra,0):Rat([1])}
        for i in [0]*j+[1]*k:
            B=defaultdict(Rat)
            for m,g in A.items():
                for a in [i,2,3]+([4]if self.J else []):
                    u=list(m);u[a]+=1
                    B[tuple(u)]+=g*(M[a]-(m[a]-self.extra if a==3 else m[a]))
            A=B
        return A

def surface(S,D,E,shift='y'):
    """Coefficient of s^-1 * log(beta). All s-dependent factors are affine."""
    g=ring().gens();s=g[3]
    P=Set(D)
    q=P.lookup[fkey(s)]
    H={};diag=eye(2);log=Mat([[0,0],[1,0]])
    M={};R={}
    for j,k in enumerate(P.keys):
        if j==q:continue
        f=pp(k);h=f.subs({3:0});assert h
        add(H,h,diag*int(D[k][0,0]));M[j]=h
        a=f.derivative(3)
        if not a:continue
        assert not a.derivative(3)
        for t,n in a.terms():
            for i,z in enumerate(t):
                if z:add(H,g[i],zero(2))
        R[j]=a
    for Q0 in ([S.beta]if shift=='y' else [S.beta,S.x/S.y]):
        (h,t),=Q0.D.items()
        for k,z in zip(S.K.keys,h):
            if z:add(H,pp(k),log,z)
    K=Set(H)
    maps={j:K.product([(f,1)])for j,f in M.items()}
    diff={j:[K.product([(ring().from_dict({e:c}),1),(M[j],-1)])for e,c in a.terms()]for j,a in R.items()}
    A=defaultdict(Poly)
    for k,v in E.items():
        n=-1-k[q]
        if n<0:continue
        r=K.one
        for j,x in maps.items():
            if k[j]:r=mul(r,power(x,k[j]))
        w={(n,r[1]):v*r[0]}
        for j,row in diff.items():
            Y=Poly([k[j],D[P.keys[j]][0,0]])
            B=defaultdict(Poly)
            for (m,pt),a in w.items():
                B[m,pt]+=a;G={pt:a}
                for l in range(1,m+1):
                    factor=(Y-l+1)*Q(1,l)
                    if not factor:break
                    T=defaultdict(Poly)
                    for key,y in G.items():
                        for c,u in row:T[plus(key,u)]+=y*c*factor
                    G=T
                    for key,y in G.items():B[m-l,key]+=y
            w=B
        for (m,pt),y in w.items():
            if not m:A[pt]+=y
    return H,{k:v for k,v in A.items()if v}

def align(I,p,J,U):
    I,J,U=turn((I,p,J),U)
    if len(J)>1 and J[0]==12 and set(J[1:])=={13}:
        Z=[]
        m=len(J)-1
        for r in range(m+1):
            W=[(j,(x-(m if not r else m-r+1),y,a,b),d,v if not r else -v,i)for j,(x,y,a,b),d,v,i in U]
            # 1/[L(L+x)^m] = x^-m/L - sum_{r=1..m} x^(r-m-1)/(L+x)^r.
            Z.append(((12,)if r==0 else (13,)*r,W))
        return Z
    return [(J,U)]
def reduce_rows(U):
    H=defaultdict(Poly)
    for j,X,D,q,i in U:H[X,D]+=Poly([0]*j+[q])
    return H
def summed(I,J,sec,sig,show=False):
    C=defaultdict(Poly);ref=None
    for m,U in sig.items():
        S=TCycle(I,J,m)if I[0]==13 else Square(I,J,sec,False,m)
        if ref is None:ref=S
        else:assert S.D==ref.D and S.K.keys==ref.K.keys
        start=monotonic()
        for j,((X,D),w) in enumerate(reduce_rows(U).items()):
            if not w:continue
            for k,v in S.expression([(0,X,D,Q(1),0)]).items():
                if v:C[k]+=w*Poly(v.coeffs())
        if show:print('prepared',I,J,m,len(U),len(C),round(monotonic()-start,2),flush=True)
    C={k:v for k,v in C.items()if v}
    D=ref.D
    return ref,D,C
def setup(I,p,J,U):
    for g,W in align(I,p,J,U):
        by=defaultdict(list)
        for row in W:by[-degree(I,g,row[1])].append(row)
        assert all(1<=j<=2 for j in by)
        secs=(0,1)if g and g[0]in (3,5,12) else (None,)
        for sec in secs:
            yield g,by,sec
def choose_order(S,D):
    if type(S)==TCycle:return S.active
    if S.J and set(S.J)=={12}:
        return next(u[-2]for u in S.orders(D)if u[-2][:3]==(2,7,0))
    return order0(D,S.active)
def report(S,D,E,show):
    active=list(S.active)
    if not E:return {},()
    val=audit(D,E,active,False)
    s_axis=active.index(3)
    bad=[(a,v)for a,u,v in val if not u and v<=0]
    k=Set(D).lookup[fkey(ring().gens()[3])]
    if show:print('terms',len(E),len(val),bad,'minimum',min(v[k] for v in E),flush=True)
    assert all(v==[int(i==s_axis)for i in range(len(active))]for v,g in bad)
    return bad,choose_order(S,D)
def select(idx,c,p4=False):
    Z=[(I,p,J,U)for(I,p,J,r),U in data().items()if c==r and U[0][-1]==idx and (len(p)==4)==p4]
    assert len(Z)==1,(idx,c)
    return Z[0]
