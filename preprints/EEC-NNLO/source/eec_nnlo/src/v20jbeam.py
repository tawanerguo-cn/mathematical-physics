"""FAf 012+0123^k with D02 D12 poles and no D13 pole. b=-epsilon."""
from v20jetsch import cases
from v20kq import Q,Rat,ctx,apart,shift,delta,expgen
from v20jetone_exact import kernel,periods,word_numeric,mult
from v20jetind_boundary import horizontal,gamma_ratio,N
from v20input import results
from functools import lru_cache
from itertools import product
from collections import defaultdict,Counter
from math import prod
from flint import fmpq_mat as Mat
import sympy as s
import json
import os

_precision=max(10,int(os.environ.get('V20JBEAM_PRECISION','10')))
ctx.cap=_precision
def rat(t):return Rat(t,prec=_precision)
b=rat([0,1]);one=rat([1]);h=1+b
zero=lambda:rat([])
def clean(t):return {k:v for k,v in t.items()if v.coeffs()}
def data(p=(0,2)):
    return {k:v for k,v in cases(4).items()if k[0] in ((7,15),(7,15,15)) and k[1]==p}

# Arithmetic of the distance polynomials in x,y,r,D,E,S. The last exponent
# contributes a *numerator* S. The final S^(b-k) is included later.
nil=(0,)*6
def plus(*p):
    v=defaultdict(zero)
    for f in p:
        for a,w in f.items():v[a]+=w
    return clean(v)
def times(*p):
    v={nil:one}
    for f in p:
        u=defaultdict(zero)
        for a,w in f.items():
            for c,d in v.items():u[shift(a,c)]+=w*d
        v=clean(u)
    return v
def term(q=1,*k):
    p=[0]*6
    for j in k:p[j]+=1
    return {tuple(p):one*q}
Dij={(0,1):term(),(0,2):term(1,3),(1,2):term(1,4)}
def dist(i,j):
    if i==j:return {}
    return Dij[min(i,j),max(i,j)]
def V(i):return plus(term(-1,5),*(times(term(1,j),dist(i,j))for j in range(3)if j!=i))

def outside(D):
    edges=[i for i,k in enumerate((D[1],D[3],D[4]))for _ in range(k)]
    assert len(edges)<=2 and D[0]==D[2]==-1 and D[3]>=0
    if not edges:return [term()]
    if len(edges)==1:return [V(edges[0]),term(1,5)]
    i,j=edges
    mid=plus(times(term(1+1/h),plus(V(i),V(j))),times(term(-1/h),dist(i,j)))
    return [times(V(i),V(j)),times(mid,term(1,5)),term(1,5,5)]

def rising(a,n):return prod((a+i for i in range(n)),start=one)
@lru_cache(None)
def pref(k,e,n):
    # Removed 8 e^(-3 gamma b) Gamma(1-2b) Gamma(1+6b) / (b^2 Gamma(1+7b)).
    A=3+k-e;B=1+e-n
    assert A>0 and B>0
    beta=rising(1+6*b,A-1)*rising(1+b,B-1)/rising(1+7*b,A+B-1)
    return beta*rising(h,n)*[one/h,-one,b][k-n]/h

def combine():
    out=defaultdict(zero)
    for (I,p,J),rows in data().items():
        k=I.count(15)
        for m,X,D,z,idx in rows:
            x,y,r,e=X
            for n,row in enumerate(outside(D)):
                c=pref(k,e,n)*z*b**m
                for (a,d,l,f,g,v),w in row.items():
                    key=(idx,x+2+a,y+2+d,r+1+l,0,-J.count(5),0,f-1,g-1,k-v)
                    out[key]+=w*c
    return clean(out)

def angles(table):
    ans=defaultdict(zero)
    def add(idx,v,x,y,r,f,g,q,d,e,k):
        if not v.coeffs():return
        assert k>=0
        def put(l,w,a=0,c=0,t=0,u=0,z=0,p=0):
            ans[idx,l,(x+a,y+c,r+t,f+u,g+z,q+p)]+=v*w
        if d==e==-1:
            if k==0:put(3,1);return
            add(idx,v,x-1,y-1,r,f,g,q,d,e,k-1)
            add(idx,-v,x,y-1,r+1,f,g,q,0,e,k)
            add(idx,-v,x-1,y,r+1,f,g,q,d,0,k)
            return
        if e>0:
            add(idx,v,x,y-1,r-1,f,g,q,d,e-1,k-1)
            add(idx,-v,x+1,y,r-1,f,g,q,d,e-1,k)
            add(idx,-v,x+1,y-1,r,f,g,q,d+1,e-1,k)
            return
        if d>0 and e<0:
            add(idx,v,x-1,y,r-1,f,g,q,d-1,e,k-1)
            add(idx,-v,x,y+1,r-1,f,g,q,d-1,e,k)
            add(idx,-v,x-1,y+1,r,f,g,q,d-1,e+1,k)
            return
        if d>0:
            assert (d,e)==(1,0)
            add(idx,v,x,y,r-1,f,g,q-1,0,0,k-1)
            add(idx,v,x,y+2,r,f,g,q-2,0,0,k)
            add(idx,-v,x+1,y+1,r-1,f,g,q-2,0,0,k)
            return
        assert k in (1,2,3),(k,d,e)
        if d==e==0:
            if k==1:put(0,Q(-1,2),t=-1,p=-1)
            elif k==2:put(0,b/(1-b),-1,-1,-1)
            else:put(0,b*(1-2*b)/((1-b)*(2-b)),-2,-2,-1,p=1)
            return
        assert (d,e) in ((-1,0),(0,-1))
        i=1 if d<0 else 2
        a,c,u,z=(-1,0,-1,0) if e<0 else (0,-1,0,-1)
        if k==1:put(i,1,a,c,0,u,z)
        else:
            add(idx,v*(k-1-3*b)/(k-1-b),x+a,y+c,r,f+u,g+z,q,d,e,k-1)
            add(idx,v,x+a,y+c,r+1,f+u,g+z,q+1,0,0,k)
    for (idx,*K),v in table.items():add(idx,v,*K)
    return clean(ans)

def conn():
    L=[s.zeros(4)for _ in range(6)]
    def setrow(i,j,w):
        for m,z in zip(L,w):m[i,j]=z
    setrow(0,0,(4,4,1,0,0,-3))
    setrow(1,1,(2,3,0,0,3,0))
    setrow(2,2,(3,2,0,3,0,0))
    setrow(3,3,(3,3,2,0,0,0))
    setrow(1,0,(-1,1,1,0,0,0))
    setrow(2,0,(1,-1,1,0,0,0))
    setrow(3,1,(-1,0,0,0,1,0))
    setrow(3,2,(0,-1,0,1,0,0))
    R=[L[i]for i in (2,0,5,3)]
    A=[s.diag(*(4*[m]))for m in (L[1],L[4],s.zeros(4))]
    for i,j in product(range(4),repeat=2):
        if i==j:continue
        for k,n in enumerate(delta(0,i,j)[1]):
            if n:
                A[k][4*i:4*i+4,4*i:4*i+4]+=R[j]*n
                A[k][4*i:4*i+4,4*j:4*j+4]-=R[j]*n
    return R,A

def reduce_both(tab,systems=None,first_only=False):
    R,A=systems or conn()
    d=R[0].rows
    def stage(mode,M,t):
        D=M[0].rows
        mat=[Mat([[int(x) for x in r]for r in m.tolist()])for m in M]
        @lru_cache(None)
        def inverse(i,n):
            w=mat[i] if n<0 else sum(mat,Mat(D,D))
            u=Q(-1,n+1)
            out=defaultdict(list)
            for j,B in enumerate(mat):
                if i==j:continue
                p=[u*B]
                for k in range(N+1):p.append((w*p[-1])*u)
                for a in range(D):
                    for c in range(D):
                        vals=[v[a,c]for v in p]
                        if any(vals):out[a].append((j,c,rat([0]+vals)))
            return out
        @lru_cache(None)
        def reduce(i,n,k):
            if n==-1:return {(i,k,(0,0,0)):one}
            out=defaultdict(zero)
            for j,l,c in inverse(i,n)[k]:
                p=[0]*len(M);p[i]=n+1;p[j]-=1
                for (m,a,Y),w in apart(mode,tuple(p)).items():
                    if (m,a)==(i,n):
                        assert n>=0 and w==1 and not any(Y)
                        continue
                    for (h,y,C),z in reduce(m,a,l).items():out[h,y,shift(Y,C)]+=w*c*z
            return clean(out)
        out=defaultdict(zero)
        for (idx,i,U),v in t.items():
            if mode==0:
                x,y,r,f,g,q=U
                ex=(r,x,q,f);tail=(y,g,0);v=v*(-1)**((x+q)%2)
            else:
                ex=U;tail=(0,0,0);v=v*(-1)**(U[1]%2)
            for (p,n,H),w in apart(mode,ex).items():
                for (j,l,G),z in reduce(p,n,i).items():
                    if mode:
                        assert not any(G+H)
                        out[idx,j,l]+=v*w*z
                    else:out[idx,j*D+l,shift(shift(G,H),tail)]+=v*w*z
        return clean(out)
    mid=stage(0,R,tab)
    return mid if first_only else stage(1,A,mid)

def boundary(R,A):
    start1=[s.Matrix([1,1,1,0])]+[s.zeros(4,1)]*N
    start2=[s.Matrix([0,0,0,2*v])for v in gamma_ratio((1,1,-1,-1),(2,-2))]
    V=horizontal(R[0],R[1],start1,1)
    W=horizontal(R[0],R[1],start2,2)
    C=[]
    for v,w in zip(V,W):
        t=(v+w).applyfunc(s.expand)
        c=s.Matrix.vstack(t,-R[1].inv()*R[0]*t,s.zeros(8,1))
        assert ((A[1]-5*s.eye(16))*c).applyfunc(s.expand).is_zero_matrix
        C.append(c)
    return C

def transport(A,C,N=5):
    G=periods(N)
    d=A[0].rows
    L=[[s.zeros(d,1)for n in range(N+1)]for _ in range(3)]
    L[1]=[-x/5 for x in C[:N+1]]
    for n,i,K in kernel(A,G,N):
        for k in range(N-n+1):L[i][n+k]+=K*C[k]
    inv=-A[0].inv()
    for k in range(N+1):
        for i in (1,2):L[i][k]=L[i][k].applyfunc(s.expand)
        L[0][k]=(inv*(A[1]*L[1][k]+A[2]*L[2][k])).applyfunc(s.expand)
    return L

def solve():
    rec=combine();ang=angles(rec)
    R,A=conn();C=boundary(R,A)
    rows=reduce_both(ang)
    L=transport(A,C)
    by=defaultdict(lambda:[s.S.Zero]*6)
    for (idx,j,l),p in rows.items():
        for k in range(6):
            for i in range(k+1):
                if p[i]:by[idx][k]+=s.Rational(str(p[i]))*L[j][k-i][l]
    pref=expgen(lambda j:2**j+(-6)**j-(-7)**j,5)
    groups={i:mult([8*v for v in pref],a)for i,a in by.items()}
    total=[s.expand(sum(v))for v in zip(*groups.values())]
    out=dict(scope='K3q;4 FAf, I=(7,15^k), p=(0,2) only. Full Born prefactor included.',
             records={str(v[0][-1]):len(v)for v in data().values()},
             sizes=[len(rec),len(ang),len(rows)],powers=list(range(-4,2)),
             b=total,epsilon=[(-1)**i*v for i,v in enumerate(total)],by_group_b=groups)
    print(out['sizes'],total,flush=True)
    (results/'v20jbeam.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':solve()
