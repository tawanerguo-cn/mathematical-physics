"""Reciprocal Schwinger coordinates of A1_A2_C1_C2 give a star on four collinear points."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_c27 import *
from itertools import combinations
EDGES=tuple(combinations(range(4),2))
T5='A1_A2_C1_C2'
def ix(i,j):return EDGES.index(tuple(sorted((i,j))))
def L(i,j):
    m=s.zeros(6);h=ix(i,j)
    for k in range(4):
        if k in (i,j):continue
        x,y=ix(i,k),ix(j,k)
        m[x,x]-=1;m[x,y]+=1
        m[y,y]-=1;m[y,x]+=1
    for k in range(4):
        for l in (i,j):
            if k!=l:m[h,ix(k,l)]-=1
    assert m*m==-2*m
    return m
# positive distances in powers of t, 1-t, w, 1-w, 1-tw, 1-t(1-w).
DISTS=((0,0,0,0,0,0),(0,-1,0,0,0,1),(0,-1,0,0,0,0),
       (1,-1,1,0,0,0),(1,-1,0,0,0,0),(1,-1,0,1,0,0))
def conn5(a,c):
    I=s.eye(6)
    A=[n*I for n in (4,-4,2,2,0,0)]
    C=sum((L(i,j)for i,j in EDGES),s.zeros(6))
    assert C==-6*I
    for (i,j),q in zip(EDGES,DISTS):
        v=L(i,j)
        for k,r in enumerate(q):
            if r:A[k]+=r*v
    B=[n*I for n in (a+c,-a-c,c,a,0,0)]
    return A,B
def inverse7(A,B):
    n=A.rows;J=Mat(7*n,7*n)
    x=s.Symbol('x')
    right=(A+x*B).inv()
    @cache
    def fraction(t):
        num,den=s.cancel(t).as_numer_denom()
        def poly(p):return P([Q(str(i))for i in s.Poly(p,x).all_coeffs()[::-1]])
        a,d=poly(num),poly(den)
        j=next(i for i,q in enumerate(d.coeffs())if q)
        assert j<=2,(a,d)
        g=Series([0]*(2-j)+a.coeffs(),prec=9)/Series(d.coeffs()[j:],prec=9)
        return tuple(g[i]for i in range(9))
    for i in range(n):
        for j in range(n):
            if not right[i,j]:continue
            p=fraction(right[i,j])
            for q in range(7):
                for t in range(max(q-2,0),7):J[q*n+i,t*n+j]=p[t-q+2]
    return J
def ext7(A,B):
    return [mat(lifted(a,b,7))for a,b in zip(A,B)]
def stack7(A):
    V=A.tolist()
    return Mat([V[(j+3)*24+6*i+k]for i in range(4)for j in range(4)for k in range(6)])
class Star(Kernel):
    def __init__(self,a,c):
        self.a=a;self.c=c
        F,G=conn5(a,c)
        Z=[lifted(x,y,4)for x,y in zip(F,G)]
        self.M=[None,tuple(map(mat,Z[2:])),tuple(map(mat,push(Z)))]
        self.w=ext7(F[2:4],G[2:4]);self.t=ext7(push(F),push(G))
        self.C0=inverse7(F[2],G[2]);self.C1=inverse7(F[3],G[3])
        self.L=inverse7(s.diag(*([F[0]]*4)),s.diag(*([G[0]]*4)))
        self.H=inverse7(push(F)[1],push(G)[1])
    def initial(self,g):
        Y=[Mat([[0]]*18+[[Q(x)/3]]*6+[[0]]*18)for x,y in g]
        ans=[]
        for k in range(5):
            V=moment(Y,self.w,k)
            C=columns(Y[k],{max(k-1,0):Q(1)})
            D=C+self.w[0]*V[0]+self.w[1]*V[1]
            A=V[0]+self.C0*C
            B=V[1]-self.C1*D
            assert not erase(self.w[0]*A+self.w[1]*B,6),('w',k)
            x,y=single(A,k),single(B,k)
            out=Mat(168,1)
            for i in range(42):
                p=i//6*24+i%6
                out[p,0]=x[i,0];out[p+6,0]=y[i,0]
            ans.append(out)
        return ans
    def periods(self,g):
        Y=self.initial(g);K=[]
        for k in range(5):
            C=columns(Y[k],{max(k-1,0):Q(1)})
            V=moment(Y,self.t,k)
            D=C+sum((a*v for a,v in zip(self.t,V)),Mat(168,12))
            ans=[stack7(V[0]+self.L*C),stack7(V[1]-self.H*D),stack7(V[2])]
            assert not sum((a*v for a,v in zip(self.M[2],ans)),Mat(96,12)),('t',k)
            K.append(Mat(sum((v.tolist()for v in ans),[])))
        return K
if __name__=='__main__':
    F,G=conn5(-2,3)
    for m in [*F[:4],*push(F)[:2]]:print(m.charpoly().factor_list(),flush=True)
    M=Star(-2,3)
    print(len(M.periods(smooth(((-2,0,1),(1,0,3),(3,0,-1))))))
