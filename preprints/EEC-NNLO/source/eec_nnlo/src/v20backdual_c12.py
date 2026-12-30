"""A7_C1_C2: two positive Schwinger variables give one Gauss period in xi."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_four import *
from v20backdual_mirror import mirror
C12='A7_C1_C2'
@cache
def J(a,m):
    """int g^(a+b)/(1-xi+xi*g)^m dg in 1 and F=b*xi*J(0,1)."""
    t=defaultdict(R)
    def step(a,m,i,j,c=1):
        for (x,y,k),r in J(a,m).items():t[x+i,y+j,k]+=r*c
    if m>1:
        step(a,m-1,0,-1,(m-a-2-b)/(m-1))
        t[0,-1,0]+=R(1)/(m-1)
    elif a>0:
        t[-1,0,0]+=1/(a+b)
        step(a-1,1,-1,1,-1)
    elif a<0:
        t[0,-1,0]+=1/(a+1+b)
        step(a+1,1,1,-1,-1)
    else:t[-1,0,1]=1/b
    return {k:q for k,q in t.items()if q}
@cache
def hyper(X,Y,h):
    y=defaultdict(R)
    for j in range(Y):
        for key,q in J(h-Y-1+j,X).items():y[key]+=q*((-1)**j*comb(Y-1,j))
    return {k:r for k,r in y.items()if r}

def data(h):
    name,f,B,u,v,d=h
    out={}
    pre={}
    for (col,i,j,x,y),p in d.items():
        if (x,y)not in pre:
            r=ybeta(x,u,v)*poch(f,-2)
            pre[x,y]=[(a,b,k,shifted(r*t))for (a,b,k),t in hyper(x,y,u+v).items()]
        m=Series(p.coeffs(),prec=6)
        A=i+j-B[5]-x
        for a,b,k,t in pre[x,y]:
            z=(A-1,-A+B[6]+v+B[2]+B[4]+y-1+a,j-1+b,i-1+a,-B[2],-B[4]-y-a-b)
            addterm(out,(z,k,col),m*t)
    print('uncancelled',len(out),usage(),flush=True)
    return compress(out,1),smooth(((-2,0,1),))

def inverse_laurent(A,B):
    n=A.rows
    J=Mat(2*n,3*n)
    x=s.Symbol('x')
    right=(A+x*B).inv()
    @cache
    def fraction(t):
        num,den=s.cancel(t).as_numer_denom()
        def poly(p):return P([Q(str(i))for i in s.Poly(p,x).all_coeffs()[::-1]])
        return series(poly(num),poly(den))
    for i in range(n):
        for j in range(n):
            if right[i,j]:
                p=fraction(right[i,j])
                for t in range(2):
                    for l in range(3-t):J[t*n+i,(l+t)*n+j]=p[l]
    return J
def cut(x):
    n=x.nrows()//3
    return Mat(x.tolist()[n:])
def moment(Y,M,k):
    # As in regular(), now without reducing each seed to a single weight.
    R=[Mat(M[0].nrows(),12)for _ in M]
    for j in range(k):
        src=Y[j]
        for w in product(range(len(M)),repeat=k-j-1):
            x=src
            for i in reversed(w):x=M[i]*x
            if not x:continue
            for l in range(len(M)):
                z=endpoint((l,)+w,max(j-1,0))
                if z:R[l]+=columns(x,z)
    return R
def single(A,j):
    j=max(j-1,0)
    assert all(not A[i,k]for i in range(A.nrows())for k in range(A.ncols())if k!=j)
    return Mat([[A[i,j]]for i in range(A.nrows())])

class Two(Kernel):
    def __init__(self,a,c):
        self.a=a;self.c=c
        I=s.eye(2)
        A=[2*I,s.diag(1,0),s.Matrix([[1,0],[-1,2]]),s.diag(1,0),s.zeros(2),s.Matrix([[0,0],[1,0]])]
        B=[v*I for v in (a+c,-a-c,c,a,0,0)]
        Z=[lifted(x,y,2)for x,y in zip(A,B)]
        self.M=[None,tuple(map(mat,Z[2:])),tuple(map(mat,push(Z)))]
        self.Mw=[mat(lifted(x,y,3))for x,y in zip(A[2:4],B[2:4])]
        self.Mt=[mat(lifted(x,y,3))for x,y in zip(push(A),push(B))]
        self.A=push(A);self.B=push(B)
    def initial(self,G):
        v=conv(G,smooth(((1,0,1),(-1,0,1))))
        Y=[Mat([[0],[0],[x],[x-v[n][0]],[0],[0]])for n,(x,y)in enumerate(G)]
        H=[]
        inv0=self.Mw[0].inv()
        for k in range(5):
            V=moment(Y,self.Mw,k)
            C=columns(Y[k],{max(k-1,0):Q(1)})
            D=C+self.Mw[0]*V[0]+self.Mw[1]*V[1]
            A=V[0]+inv0*C
            B=V[1]
            for j in range(12):
                assert D[1,j]==D[3,j]==D[5,j]==D[4,j]==0
                B[0,j]-=D[0,j]-self.a*D[2,j]
                B[2,j]-=D[2,j]
            assert not self.Mw[0]*A+self.Mw[1]*B
            x,y=single(A,k),single(B,k)
            h=Mat(24,1)
            for i in range(6):
                q=i//2*8+i%2
                h[q,0]=x[i,0];h[q+2,0]=y[i,0]
            H.append(h)
        return H
    def periods(self,G):
        Y=self.initial(G)
        L=inverse_laurent(2*s.eye(8),(self.a+self.c)*s.eye(8))
        H=inverse_laurent(self.A[1],self.B[1])
        out=[]
        for k in range(5):
            C=columns(Y[k],{max(k-1,0):Q(1)})
            V=moment(Y,self.Mt,k)
            D=C+sum((a*v for a,v in zip(self.Mt,V)),Mat(24,12))
            A=[cut(V[0])+L*C,cut(V[1])-H*D,cut(V[2])]
            z=[Mat([M.tolist()[j]for j in [0,1,8,9,2,3,10,11,4,5,12,13,6,7,14,15]])for M in A]
            assert not sum((m*v for m,v in zip(self.M[2],z)),Mat(16,12)),k
            out.append(Mat(sum((v.tolist()for v in z),[])))
        return out
def solve(h):
    st=time.monotonic()
    raw,g=data(h)
    print('compressed',len(raw),usage(),flush=True)
    total=defaultdict(Q)
    for a,c in PAIRS:
        M=Two(a,c)
        try:z=M.integrate(raw,False)
        finally:M.clear()
        print('contract',a,c,len(z),min((r.valuation()for r in z.values()if r.length()),default=10),flush=True)
        assert min((p.valuation()for p in z.values()if p.length()),default=9)>=1
        K=M.periods(g)
        for (i,col),p in z.items():
            for n,r in enumerate(p.coeffs()[:6]):
                if not r:continue
                for l,w in enumerate(K[:6-n]):
                    for j in range(12):
                        if w[i,j]:total[col,n+l-1,j]+=r*w[i,j]/6
    print('done',round(time.monotonic()-st,2),usage(),flush=True)
    return {k:q for k,q in total.items()if q}
def main():
    for k in (3,2):
        for f,prefix in ((group,k),(mirror,f'm_{k}')):
            for h in f(k,(C12,)):
                print(prefix,h[0],len(h[-1]),flush=True)
                t=solve(h)
                print(formula(t)['0'],flush=True)
                write(prefix,C12,t)
if __name__=='__main__':main()
