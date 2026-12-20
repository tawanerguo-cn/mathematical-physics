"""K3q;4 one triple recoil invariant. kq angular basis times a single Gauss function."""
from v20jet4 import series
from v20kq import Q,Poly,Rat,ctx,angular,shift,times,delta,apart,connection
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb,prod
import sympy as sy
from v20input import results

def groups():
    for i,(I,J,P)in enumerate(series()):
        if tuple(I)not in ((7,),(7,7),(13,),(13,13)):continue
        active=[]
        for t in P:
            D=t[3]
            if I[0]==7:
                assert sum(D[k]<0 for k in (1,3,4))<=1
                continue
            if D[2]>=0 and D[3]>=0:continue
            assert len(I)==1 and [D[2],D[3]].count(-1)==1 and min(D[2],D[3])==-1
            active.append(t)
        yield i,I,J,P,active

def canonical(idx,c,X,D,J):
    # x=0, y=leg coupled to detector 1, r=integrated spectator.
    x,w,y,r=X;u,v,e,f,m=D
    if e!=-1:
        y,r=r,y;u,v=v,u;e,f=f,e
        assert set(J)<={5,13,14}
    assert e==-1
    t=[]
    a=[x,y-1,r,0,0,0]
    for j in J:
        if j==5:a[4]-=1
        elif j==6:t.append(4)
        elif j==7:t.append(2)
        elif j==14:t.append(0)
        else:assert j==13
    k=len(t)
    A=2+k-w;B=3+w
    assert A>=1 and B>=1
    # partial-fraction the two outer propagators (1-s*t).
    if not t:terms=[(-1,1,a)]
    elif k==1:terms=[(t[0],1,a)]
    else:
        assert t in ([4,2],[4,0])
        a[2-t[1]]-=1
        terms=[]
        for j,s in zip(t,[1,-1]):
            h=a.copy();h[j]+=1
            terms.append((j,s,h))
    # tensor average of the optional |v-e|^2 numerator; scaleless remainder drops
    l=-u-v-m
    if f==0:
        numer=[(l,v,m,Q(1))]
    else:
        assert f==1
        numer=[(l,v,m,Q(1,2)),(l,v+1,m,Q(-1,2)),(l,v,m+1,Q(1,2)),
               (l-1,v,m,Q(-1,2)),(l-1,v+1,m,Q(1,2)),(l-1,v,m+1,Q(1,2))]
    for j,s,ex in terms:
        for L,d,r,n in numer:
            assert L in (1,2)
            yield (idx,c,A,B,j,L),(*ex[:3],d,r,1,*[-v for v in ex[3:]]),n*s

def reduce_ang():
    # Keep the outer kernel's argument when v20kq's x,y exchange is made.
    out=defaultdict(Poly)
    def put(C,V,x,y,r,d,e,k,u,v,w):
        if k==0:
            if d<0 and e<0:
                assert d==e==-1
                out[C,(x,y,r,d,e,k,u,v,w)]+=V
            return
        if e<0 and d<0:
            put(C,V,x-1,y-1,r,d,e,k-1,u,v,w)
            put(C,-V,x,y-1,r+1,d+1,e,k,u,v,w)
            put(C,-V,x-1,y,r+1,d,e+1,k,u,v,w)
        elif e<0:
            idx,c,a,b,j,l=C
            put((idx,c,a,b,{0:1,1:0,2:2,3:4,4:3,-1:-1}[j],l),V,y,x,r,e,d,k,v,u,w)
        elif e>0:
            put(C,V,x,y-1,r-1,d,e-1,k-1,u,v,w)
            put(C,-V,x+1,y,r-1,d,e-1,k,u,v,w)
            put(C,-V,x+1,y-1,r,d+1,e-1,k,u,v,w)
        else:out[C,(x,y,r,d,e,k,u,v,w)]+=V
    for idx,I,J,P,T in groups():
        for c,b,X,D,p,q in T:
            for C,ex,n in canonical(idx,c,X,D,J):put(C,Poly([0]*b+[Q(p,q)*n]),*ex)
    return {k:v for k,v in out.items()if v}

def compile_rows(cap=7,point=None):
    ctx.cap=max(ctx.cap,cap)
    def Qs(t):return Rat(t,prec=cap)
    b=Qs([0,1])if point is None else point
    one=Qs([1])if point is None else Q(1)
    def zero():return Qs([])if point is None else Q(0)
    @lru_cache(None)
    def M(j):
        return prod(((6*b+k)/(8*b+1+k)for k in range(j)),start=one)
    @lru_cache(None)
    def kernel(A,B,j,L):
        out=defaultdict(zero)
        fac=one if L==1 else (one-3*b)/(one-b)
        for t in range(B):
            f=fac*((-1)**t*comb(B-1,t))
            n=A+t
            if j<0:out[-1,0]+=f*M(n)
            else:
                out[j,-n]+=f
                for k in range(n):out[-1,k-n]-=f*M(k)
        return out
    table=defaultdict(zero)
    for ((idx,c,A,B,j,L),q,m),v in angular(reduce_ang()).items():
        V=Qs(v.coeffs())if point is None else v(point)
        for (arg,p),N in kernel(A,B,j,L).items():
            U=list(m)
            if j>=0:U[j]+=p
            table[arg,(idx,c),q,tuple(U)]+=N*V
    R=defaultdict(dict)
    for (j,C,q,m),V in table.items():
        if (V.coeffs() if point is None else V):
            R[j][C,q,m]=V
    return R

def matrices(arg):
    # Each residual angular system has basis (B,P,G,H*B,H*P,H*G).
    R,Y,T=connection()
    if arg<0:return R,(Y,T,sy.zeros(3))
    T0=sy.Matrix([[0,0],[8,-8]])
    T1=sy.Matrix([[0,0],[-8,2]])
    c=[sy.zeros(2)for _ in range(6)]
    c[arg]=T0;c[(arg+3)%6]=T1
    def lift(K,i):
        return sy.kronecker_product(sy.eye(2),K)+sy.kronecker_product(c[i],sy.eye(3))
    return tuple(lift(m,i)for m,i in zip(R,(2,0,5,3))),(lift(Y,1),lift(T,4),sy.zeros(6))

def systems(arg):
    R,Q0=matrices(arg);d=R[0].rows
    A=[sy.diag(*(4*[v]))for v in Q0]
    for i in range(4):
        for j in range(4):
            if i==j:continue
            s,u=delta(0,i,j)
            for k,n in enumerate(u):
                if not n:continue
                A[k][d*i:d*i+d,d*i:d*i+d]+=R[j]*n
                A[k][d*i:d*i+d,d*j:d*j+d]-=R[j]*n
    return R,A

if __name__=='__main__':
    T=compile_rows()
    print('raw',len(reduce_ang()))
    for arg,R in T.items():
        A=systems(arg)[1]
        print(arg,len(R),[dict(a.eigenvals())for a in A],flush=True)
