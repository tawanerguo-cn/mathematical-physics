"""Euler periods at eta=tau*b; retain Laurent coefficients tau^0 and tau^-1."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_form import *
from v20rvjet_rat import s,Mat,eye,mat
from v20rvjet_apush import BoxEuler,delta
from v20rvjet_astage import grouped
from v20vseries_uvred import reduce,TARGET
from v20vseries_half import mul
from itertools import product
from math import factorial

def push(A):
    root=A[2:];d=A[0].rows
    F=[s.diag(*(4*[v]))for v in (A[0]+A[4]+A[5],A[1],s.zeros(d))]
    for i,j in permutations(range(4),2):
        for k,c in enumerate(delta(1,i,j)[1]):
            if c:
                F[k][i*d:i*d+d,i*d:i*d+d]+=c*root[j]
                F[k][i*d:i*d+d,j*d:j*d+d]-=c*root[j]
    return F
def extend(A,B,n):
    return s.diag(*(n*[A]))+s.kronecker_product(s.eye(n)[:,1:].row_join(s.zeros(n,1)).T,B)
def lifted(A,B,n):
    J=s.zeros(n)
    for i in range(n-1):J[i,i+1]=1
    return s.diag(*(n*[A]))+s.kronecker_product(J,B)
def conv(g,h):
    def mult(a,b):return (a[0]*b[0],a[0]*b[1]+a[1]*b[0])
    return tuple(tuple(map(sum,zip(*(mult(g[i],h[n-i])for i in range(n+1)))))for n in range(5))
def series(n,d):
    # tau^-1, tau^0 and tau^1 of n/d
    if not n:return (Q(0),)*3
    j=next(i for i,q in enumerate(d.coeffs())if q)
    assert j<=1,(n,d)
    p=Series(([0]*(1-j))+n.coeffs(),prec=3)/Series(d.coeffs()[j:],prec=3)
    return tuple(p[i]for i in range(3))
def shift(g,j):
    a,b=g
    return (a+j,b)
def pos(q):return P(list(q))

def moments0(q,dim,G):
    a,d,c,h,p,m=q
    w=smooth(((c[0],c[1],1),(h[0],h[1],1),(c[0]+h[0],c[1]+h[1],-1)))
    gamma=conv(w,G)
    z=smooth(((1,0,1),(2,0,1),(3,0,-1)))
    F=[(Q(3,2)*x,Q(3,2)*y)for x,y in z]
    F[0]=(1,0)
    inner=[gamma,conv(gamma,F)][:dim]
    out=[Mat(12*dim,1)for _ in range(5)]
    for i,r in enumerate((c,h)):
        pole,finite,lin=series(P([(-1)**i]),pos(r))
        for l,seq in enumerate(inner):
            for n,(v,k)in enumerate(seq):
                w=i*dim+l
                out[n][w,0]=lin*v+finite*k
                out[n][4*dim+w,0]=finite*v+pole*k
                out[n][8*dim+w,0]=pole*v
    return out

def inverse(q,dim,end):
    # Return the two desired Laurent blocks of T_end^{-1}.
    # At t=0 only its action on the seed is needed.
    n=4*dim
    B=Mat(2*n,3*n)
    I=eye(dim)
    if dim==1:parts=[(0,I)]
    else:
        H=(Mat([[0,0],[1,-1]])if end else Mat([[0,0],[-1,-2]])/2)
        parts=[(0,I+H),(-1 if end else -2,-H)]
    def put(i,j,d,w,E):
        p=series(d,w)
        for a in range(dim):
            for b in range(dim):
                if not E[a,b]:continue
                for t in range(2):
                    for h in range(3-t):
                        row,col=t*n+i*dim+a,(h+t)*n+j*dim+b
                        B[row,col]+=p[h]*E[a,b]
    for mu,E in parts:
        z=pos(shift(q[end],mu))
        for i in range(4):
            put(i,i,P([1]),z,E)
            if end:
                j=3-i
                x,y=pos(q[i+2]),pos(q[j+2])
                h=z*(z+x+y)
                put(i,i,-y,h,E);put(i,j,y,h,E)
    return B

@cache
def endpoint(w,j):
    z=mul({w:1},TARGET[j])
    return {i:Q(str(h))for i,h in reduce(z).items()}
def columns(A,g):
    x=Mat(A.nrows(),12)
    for j,q in g.items():
        for i,v in enumerate(A.entries()):
            if v:x[i,j]=q*v
    return x

def regular(Y,M,level):
    out=[Mat(M[0].nrows(),12)for _ in M]
    for n in range(level):
        wgt=level-1-n
        if wgt==1:continue
        j=max(wgt-1,0)
        for w in product(range(3),repeat=n):
            x=Y[wgt]
            for k in reversed(w):x=M[k]*x
            if not x:continue
            for i in range(3):
                z=endpoint((i,)+w,j)
                if z:out[i]+=columns(x,z)
    return out

class Kernel(BoxEuler):
    def __init__(self,tag,a,c):
        self.tag,self.a,self.c=tag,a,c
        self.q=slopes(tag,a,c)
        self.dim=d=2 if tag=='A1_A7'else 1
        A=[x*s.eye(d)for x,y in self.q]
        B=[y*s.eye(d)for x,y in self.q]
        if d==2:
            A[0]+=s.Matrix([[0,0],[-1,-2]])
            A[1]+=s.Matrix([[0,0],[1,-1]])
        Z=[lifted(x,y,2)for x,y in zip(A,B)]
        self.M=[None,tuple(map(mat,Z[2:])),tuple(map(mat,push(Z)))]
        self.full=[mat(lifted(x,y,3))for x,y in zip(push(A),push(B))]
    def periods(self,G):
        d=self.dim;n=4*d
        Y=moments0(self.q,d,G)
        L=inverse(self.q,d,0)
        H=inverse(self.q,d,1)
        out=[]
        for k in range(5):
            seed=columns(Y[k],{max(k-1,0):Q(1)})
            V=regular(Y,self.full,k)
            x=seed+sum((A*z for A,z in zip(self.full,V)),Mat(3*n,12))
            ans=[L*seed,-(H*x),Mat(2*n,12)]
            for h,w in enumerate(V):
                for i in range(2*n):
                    for j in range(12):
                        if w[i+n,j]:ans[h][i,j]+=w[i+n,j]
            # Interleave tau on the w-root vector to match grouped().
            C=[Mat(2*n,12)for _ in range(3)]
            for h,r in enumerate(ans):
                for i in range(2*n):
                    j=(i%n//d)*2*d+(i//n)*d+i%d
                    for l in range(12):C[h][j,l]=r[i,l]
            err=sum((A*z for A,z in zip(self.M[2],C)),Mat(2*n,12))
            assert not err,('boundary',self.tag,self.a,self.c,k,[[i,j,err[i,j]]for i in range(2*n)for j in range(12)if err[i,j]][:8])
            out.append(Mat(sum([x.tolist()for x in C],[])))
        return out
    def integrate(self,raw,verbose=False):
        x=raw
        for stage in (1,2):x=grouped(stage,self,x,verbose)
        return {(k,c):v for (p,k,c),v in x.items()if v.length()}
def run():
    for tag in ['A1_A6','A1_C7','A7','A1_A7','A3_C1','A3_C7']:
        for a,c in PAIRS[:1]:
            t=time.monotonic();e=Kernel(tag,a,c)
            x=e.periods(smooth(((-2,0,1),)))
            print(tag,a,c,len(x),time.monotonic()-t,flush=True)
if __name__=='__main__':run()
