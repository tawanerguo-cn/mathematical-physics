"""CDR continuation using distinct extra-index orbits. No fitting of dimension data."""
from idt5_exact import *
from itertools import product
from functools import lru_cache
from math import prod

G5=g[0]*g[1]*g[2]*g[3]
assert G5*G5==-ID
@lru_cache(None)
def sign(a,b):
    # Extra e_i square to -1. Word is in increasing order.
    return -1 if sum((b&((1<<(i+1))-1)).bit_count() for i in range(6) if a>>i&1)%2 else 1
class Extra:
    def __init__(self,m,a=0):self.m=m;self.a=a
    def __mul__(self,o):
        if isinstance(o,Extra):
            return Extra((self.m*o.m)*sign(self.a,o.a),self.a^o.a)
        return Extra(self.m*o,self.a)
    def __add__(self,o):
        assert self.a==o.a
        return Extra(self.m+o.m,self.a)
    def __sub__(self,o):
        assert self.a==o.a
        return Extra(self.m-o.m,self.a)
    def rev(self):
        n=self.a.bit_count()
        return Extra(reverse(self.m)*(-1)**(n*(n+1)//2),self.a)

def maxindex(mu,nu,a,b,base=4):
    r=base
    for c in (mu,nu,a,b):
        if c>r:return None
        if c==r:r+=1
    return r-base

def dotn(a,b):return int(2*a[0]*b[0]-np.dot(a,b))

def kron(A,B):
    n=B.shape[0]
    l=A.nrows() if hasattr(A,'nrows') else A.rows
    return Mat([[A[i//n,j//n]*int(B[i%n,j%n]) for j in range(l*n)] for i in range(l*n)])

def generators(base):
    if base==4:return g,G5
    assert base==5
    return [kron(x,I) for x in g]+[kron(G5,J)],kron(G5,Z)

def tensor(p,mu,nu,gs,wrap,slash):
    def prop(k):return slash(k)*Q(1,dotn(k,k))
    p1,p2,p3,p4,k=p
    K=p3+p4;L=K+k
    s=dotn(K,K);t=dotn(L,L)
    H=gs[mu];V=gs[nu]
    Q1=wrap(prop(p1+L));Q2=wrap(prop(-p2-L))
    def J(U):return U*Q1*H+H*Q2*U
    def line(U,a,Y,b):
        l=wrap(prop(p1+a));r=wrap(prop(-p2-b))
        return U*l*Y*Q1*H+U*l*H*r*Y+H*Q2*U*r*Y
    P=[];S=[];W=[]
    for a,U in enumerate(gs):
        e=1 if a==0 else -1
        l=line(V,k,U,K);r=line(U,K,V,k)
        b=V*wrap(prop(p3+k))*U;d=U*wrap(prop(-p4-k))*V
        j=J(U)
        P.append((a,(l+r)*Q(e,s),U))
        S.append((a,j,(b+d)*Q(e,t)))
        part=(l-r)*Q(e,2*s)
        if nu<len(k):part=part-j*Q(e*int((-L-K)[nu]),s*t)
        W.append((a,part,U))
        W.append((a,j,(d-b)*Q(e,2*t)))
    W.append((-1,J(wrap(slash(K-k)))*Q(-1,s*t),V))
    W.append((-1,J(V)*Q(-1,s*t),wrap(slash(k+L))))
    return P,S,W
def polynomial(p,direct=False):
    # 5D base includes generic (rank five) invariant data. 4D base checks the
    # archive. Use an independent explicit (base+1)-dimensional Clifford system.
    base=p.shape[1]
    gam,aux=generators(base)
    def slash(k):
        return sum((gam[i]*(-int(k[i])) for i in range(1,base)),gam[0]*int(k[0]))
    if direct:
        def wrap(m):return kron(m,I)
        gs=[wrap(a) for a in gam]+[kron(aux,J)]
        def rev(m):return -gs[0]*m.transpose()*gs[0]
    else:
        wrap=Extra
        gs=[wrap(a) for a in gam]+[Extra(aux,1<<i) for i in range(4)]
        def rev(m):
            n=m.a.bit_count()
            return Extra((-gam[0]*m.m.transpose()*gam[0])*(-1)**(n*(n+1)//2),m.a)
    p1,p2,p3,p4=[wrap(slash(a)) for a in p[:4]]
    x=p[list(X)]
    values=[[[Q(0) for _ in range(3)] for _ in range(3)] for _ in range(5)]
    for mu in range(base+1):
        for nu in range(base+1 if direct or mu<base else base+2):
            d=tensor(p,mu,nu,gs,wrap,slash);h=tensor(x,mu,nu,gs,wrap,slash)
            left=[[(u,p1*a*p2,p3*b*p4) for u,a,b in row] for row in d]
            right=[[(v,rev(c),rev(r)) for v,c,r in row] for row in h]
            for i,j in [(0,0),(0,1),(1,0),(1,1),(0,2),(1,2),(2,0),(2,1)]:
                for u,a,b in left[i]:
                    for v,c,r in right[j]:
                        n=maxindex(mu,nu,u,v,base)
                        if n is None:continue
                        z=a*r*b*c
                        if direct:val=sum(z[i,i] for i in range(8*(base-3)))/(2*(base-3))
                        else:
                            assert z.a==0
                            val=sum(z.m[i,i] for i in range(4*(base-3)))/(base-3)
                        values[n][i][j]+=val*(-1 if (mu==0)^(nu==0) else 1)
    scale=Q(dotn(sum(p),sum(p))**2,8)
    def parts(G):
        P,S,W=G
        v=[P[0]+P[1]+S[0]+S[1],(S[0]+S[1])/2-S[2],(P[0]+P[1])/2+P[2],
           (P[1]+S[1])/2-W[1],(P[0]+S[0])/2+W[0]]
        return [Fraction(str(z*scale)) for z in v]
    return np.array([parts(G) for G in values],dtype=object)
def at(coeff,d,base=4):
    return sum(prod(d-base-j for j in range(i))*a for i,a in enumerate(coeff))
if __name__=='__main__':
    p=integer_event(31)
    start=time.time()
    h=polynomial(p)
    print('CDR sec',time.time()-start,h.astype(float))
    assert all(h[0]==raw(p))
    check=polynomial(p,True)
    print('check D=5',time.time()-start,(at(check,5)-at(h,5)).astype(float))
    assert all(at(check,5)==at(h,5))

def rank5(seed):
    rng=np.random.default_rng(seed)
    while True:
        a,b,c,d=rng.integers(-5,6,(4,5))
        p=np.stack([a*a+b*b+c*c+d*d,2*a*d,2*b*d,2*c*d,a*a+b*b+c*c-d*d],axis=1)
        if min(p[:,0])>0 and min(dotn(x,y) for x,y in combinations(p,2))>0 and np.linalg.matrix_rank(p)==5:return p
if __name__=='__main__':
    p=rank5(9871);start=time.time()
    z=polynomial(p)
    print('5D base elapsed',time.time()-start,z.astype(float),flush=True)
    y=polynomial(p,True)
    print('6D direct elapsed',time.time()-start,flush=True)
    assert all(at(y,6,5)==at(z,6,5))
