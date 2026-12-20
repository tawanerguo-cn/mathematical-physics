"""Rational reduction for the two adjacent square families.
Adapt the Taylor-regular simplex IBP in v20jetone_reduce to a different
Gauss system and add a one-dimensional IBP for the outer variable t.
"""
import json
from collections import defaultdict
from functools import lru_cache
from math import comb,prod
from time import perf_counter
import sympy as sy
from flint import fmpq_mat as Mat,fmpq as Q,fmpq_series as Rat,ctx
from v20jetsquare import groups,geometry,tensor,results
from v20kq import delta,apart,shift

def gauss_matrices(kind):
    # 2F1(-3b, db;1+b;q), theta F/b
    d=-3 if kind==7 else 3
    return sy.Matrix([[0,1],[0,-1]]),sy.Matrix([[0,0],[3*d,4-d]])

def t_matrices(kind):
    H0=sy.Matrix([[0,0],[8,-8]])
    H1=sy.Matrix([[0,0],[-8,2]])
    v=H0+sy.eye(2),H1+(-1 if kind==7 else 2)*sy.eye(2)
    if kind==7:return v
    return tuple(sy.kronecker_product(a,sy.eye(2))+sy.kronecker_product(sy.eye(2),f)
                 for a,f in zip(v,gauss_matrices(kind)))

def y_matrices():
    # x=y1, y=y2, r=y0. Roots for r: 0,1-y,1,-y.
    G,H=gauss_matrices(7)
    A=sy.eye(2)+G
    B=-2*sy.eye(2)+H
    C=3*sy.eye(2)-G-H
    R=(A,A,C,C)
    T=[sy.diag(B,B,B,B),sy.zeros(8),sy.zeros(8)]
    for i in range(4):
        for j in range(4):
            if i==j:continue
            s,u=delta(0,i,j)
            for k,n in enumerate(u):
                if not n:continue
                T[k][2*i:2*i+2,2*i:2*i+2]+=R[j]*n
                T[k][2*i:2*i+2,2*j:2*j+2]-=R[j]*n
    return R,tuple(T)

def mat(m):return Mat([[int(x) for x in row]for row in m.tolist()])
def eye(n):return Mat([[int(i==j) for j in range(n)]for i in range(n)])

class Reduction:
    def __init__(self,cap=6,point=None):
        self.cap=cap;self.point=point
        ctx.cap=max(ctx.cap,cap)
        self.one=Rat([1],prec=cap) if point is None else Q(1)
        self.b=Rat([0,1],prec=cap) if point is None else point
        self.Y=[[mat(x)for x in m]for m in y_matrices()]
        self.T={k:[mat(x)for x in t_matrices(k)]for k in (7,13)}
    def zero(self):return Rat([],prec=self.cap)if self.point is None else Q(0)
    def nonzero(self,v):return bool(v.coeffs())if self.point is None else bool(v)
    def pack(self,seq):
        if self.point is not None:return seq[0]
        return Rat(seq,prec=self.cap)
    def inverse(self,m,n):
        # (n*I + b*m)^-1
        assert n
        I=eye(m.nrows())
        if self.point is not None:return [(I*n+m*self.b).inv()]
        L=[I*Q(1,n)]
        for _ in range(self.cap-1):L.append((m*L[-1])*Q(-1,n))
        return L
    def ratio(self,a,A,b,B):
        # (a*I+t*A)^-1 (b*I+t*B)
        L=self.inverse(A,a)
        if self.point is not None:return [L[0]*(eye(A.nrows())*b+B*self.b)]
        return [m*b+(L[i-1]*B if i else Mat(A.nrows(),A.nrows()))for i,m in enumerate(L)]
    def multiply(self,L,R):
        d=L[0].nrows()
        return tuple(tuple(sum((self.pack([m[i,j]for m in L])*R[j][k]for j in range(d)),self.zero())
                           for k in range(d))for i in range(d))
    @lru_cache(None)
    def power(self,kind,root,n):
        # b int t^n Y or b int (1-t)^n Y in the b int Y/t basis
        m=self.T[kind];A=m[root];W=m[0]+m[1]
        if n==-1:
            G=A.inv()*m[0]if root else eye(A.nrows())
            return tuple(tuple(self.one*u for u in row)for row in G.tolist())
        if n<-1:return self.multiply(self.ratio(n+1,A,n+2,W),self.power(kind,root,n+1))
        return self.multiply(self.ratio(n+1,W,n,A),self.power(kind,root,n-1))
    @lru_cache(None)
    def one_dim(self,kind,a,d,k):
        # t^a (1-t)^d, single row of the period matrix
        if d==0:return self.power(kind,0,a)[k]
        if a==0:return self.power(kind,1,d)[k]
        if d>0:terms=[(a,d-1,1),(a+1,d-1,-1)]
        elif a>0:terms=[(a-1,d,1),(a-1,d+1,-1)]
        else:terms=[(a+1,d,1),(a,d+1,1)]
        return tuple(sum(w*row for w,row in zip((u[2]for u in terms),column))
                     for column in zip(*(self.one_dim(kind,j,l,k)for j,l,s in terms)))
    @lru_cache(None)
    def gauss(self,kind,p,q):
        # Shift the two numerator parameters down by p,q. The derivative
        # is kept unscaled during shifts, so b=0 never has to be divided out.
        b=self.b;h=1+b
        a=-3*b;d=(-3 if kind==7 else 3)*b
        norm=self.one
        F={(0,0):self.one}
        Z={(0,1):b}
        for count in (p,q):
            for _ in range(count):
                R=defaultdict(self.zero)
                for (j,l),v in F.items():R[j+1,l]-=d*v
                for (j,l),v in Z.items():
                    R[j,l]+=v;R[j+1,l]-=v
                norm*=(h-a)/(2*h-a-d)
                for k,v in list(R.items()):R[k]=v/(h-a)
                Z={k:(1-a)*v for k,v in R.items()}
                for k,v in R.items():F[k]=F.get(k,self.zero())+v
                a-=1
            a,d=d,a
        return [(j,l,t*norm)for (j,l),t in F.items()if self.nonzero(t)]
    @lru_cache(None)
    def outer(self,kind,n,alpha,beta,A,t,k):
        b=self.b
        df=A-1;d=1 if kind==7 else 2
        u=defaultdict(self.zero)
        for i in range(beta+1):
            # H integrates s^(6b-1). The physical power is s^(alpha+6b).
            p=alpha+1+i
            v=self.one*((-1)**i*comb(beta,i))
            u[t-p,df,d+k]+=v*(1 if n==1 else 1-p)
            m=self.one
            for j in range(p):
                u[t+j-p,df,k]-=v*m*(1 if n==1 else 1+j-p)
                m*=(6*b+j)/(1+8*b+j)
            if n==2:
                u[t-p,df,k]+=v*b*8;u[t-p,df,d+k]-=v*b*8
                # t H'=b(8-8H) + b*t/(1-t)*(8-2H)
                u[t-p+1,df-1,k]+=v*b*8;u[t-p+1,df-1,d+k]-=v*b*2
        res=[self.zero()for _ in range(2*d)]
        for (a,m,l),v in u.items():
            if not self.nonzero(v):continue
            for j,u0 in enumerate(self.one_dim(kind,a,m,l)):res[j]+=u0*v
        return res
    @lru_cache(None)
    def beta(self,a,d,m,n):
        # b B(a+m b,d+n b) after removing Gamma(1+mb) Gamma(1+nb)/Gamma(1+(m+n)b)
        b=self.b;r=self.one;k=1
        for j,l,s in [(a,m,1),(d,n,1),(a+d,m+n,-1)]:
            if j>=1:
                for t in range(1,j):r=r*(t+l*b)if s==1 else r/(t+l*b)
            else:
                k-=s;r=r/l if s==1 else r*l
                for t in range(j,0):r=r/(t+l*b)if s==1 else r*(t+l*b)
        assert k>=0
        return r*b**k
    @lru_cache(None)
    def dirichlet(self,x,y,r,w):
        return self.beta(1+x,1+y,1,1)*self.beta(1+r,2+x+y+w,1,2)
    @lru_cache(None)
    def partial(self,mode,i,n):
        M=self.Y[mode];size=M[0].nrows()
        W=M[i]if n<0 else sum(M,Mat(size,size))
        out=defaultdict(list)
        C=self.inverse(W,n+1)
        for l,E in enumerate(M):
            if i==l:continue
            D=[-m*E for m in C]
            for a in range(size):
                for b in range(size):
                    h=[e[a,b]for e in D]
                    if any(h):out[a].append((l,b,self.pack(h)*self.b))
        return out
    @lru_cache(None)
    def rec(self,mode,i,n,k):
        if n==-1:return {(i,k,(0,0,0)):self.one}
        out=defaultdict(self.zero)
        for j,l,coef in self.partial(mode,i,n)[k]:
            p=[0]*len(self.Y[mode]);p[i]=n+1;p[j]-=1
            for (m,deg,r),w in apart(mode,tuple(p)).items():
                if m==i and deg==n:
                    assert n>=0 and w==1 and not any(r)
                    continue
                for (h,b,v),z in self.rec(mode,m,deg,l).items():
                    out[h,b,shift(r,v)]+=z*coef*w
        return {key:t for key,t in out.items()if self.nonzero(t)}
    def simplex(self,table):
        stage=defaultdict(self.zero)
        for (c,k,(x,y,r,u,v,w)),pol in table.items():
            if not self.nonzero(pol):continue
            V=pol*(-1 if (x+w)%2 else 1)
            for (i,n,Y),weight in apart(0,(r,x,w,u)).items():
                for (h,l,T),coef in self.rec(0,i,n,k).items():
                    stage[c,2*h+l,shift(shift(Y,T),(y,v,0))]+=V*weight*coef
        ans=defaultdict(self.zero)
        for (c,k,t),V in stage.items():
            if not self.nonzero(V):continue
            for (i,n,Y),weight in apart(1,t).items():
                for (h,l,T),coef in self.rec(1,i,n,k).items():
                    assert not any(Y) and not any(T)
                    ans[c,h,l]+=V*weight*coef*(-1 if t[1]%2 else 1)
        return {key:v for key,v in ans.items()if self.nonzero(v)}
    def assemble(self,i,I,J,T):
        b=self.b
        raw=defaultdict(self.zero)
        for c,j,X,D,p,q in T:
            tag,a,M,k=geometry(I,J,X,D)
            v=b**j*Q(p,q)
            for (P,R,t,x0,x1,x2,z0,z1,cov),weight in tensor(I[0],M,k).items():
                f=v*weight
                if cov:f/=2*(1+b)
                raw[c,tag,P,R,t,a[0]+x0,a[1]+x1,a[2]+x2,z0,z1]+=f
        if I[0]==13:
            stage=defaultdict(self.zero);out=defaultdict(self.zero)
            for (c,tag,p,q,t,r,x,y,w,u),V in raw.items():
                if not self.nonzero(V):continue
                assert not u
                stage[c,tag,p,q,t]+=V*self.dirichlet(x,y,r,w)
            for (c,tag,p,q,t),V in stage.items():
                if not self.nonzero(V):continue
                for power,k,g in self.gauss(13,p,q):
                    for u,a in enumerate(self.outer(*tag,t+power,k)):
                        out[c,u,-1,-1]+=V*g*a
            return out
        stage=defaultdict(self.zero)
        for (c,tag,p,q,t,r,x,y,w,u),V in raw.items():
            if not self.nonzero(V):continue
            for power,k,g in self.gauss(7,p,q):
                m=(x+power,y,r+power,u+q-power,0,w+p-power)
                for j,l in enumerate(self.outer(*tag,t,0)):stage[(c,j),k,m]+=V*g*l
        return {(c,j,h,l):v for ((c,j),h,l),v in self.simplex(stage).items()}

def run(cap=6):
    r=Reduction(cap)
    tic=perf_counter()
    rows=[];audit={}
    for i,I,J,T in groups():
        out=r.assemble(i,I,J,T)
        audit[i]=dict(I=I,J=J,count=len(T),by_color=[sum(row[0]==c for row in T)for c in range(5)])
        for (c,j,h,l),a in sorted(out.items()):
            if r.nonzero(a):rows.append([i,c,j,h,l,list(map(str,a.coeffs()))])
        print('group',i,len(T),len(out),round(perf_counter()-tic,3),flush=True)
    (results/'v20jetsquare_rows.json').write_text(json.dumps(dict(cap=cap,audit=audit,rows=rows),separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':run()
