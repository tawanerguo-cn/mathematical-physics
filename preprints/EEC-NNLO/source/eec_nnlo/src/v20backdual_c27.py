"""A1_C2_C7 via a homogeneous beta and a two-endpoint hypergeometric period."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_c12 import *
TAG='A1_C2_C7'

@cache
def KT(a,c):
    t=defaultdict(R)
    def step(i,j,l,m,d):
        for (x,y,k),r in KT(i,j).items():t[x+l,y+m,k]+=r*d
    if c<0:
        z=1/(c+1-2*b)
        step(a,c+1,-1,0,(a+c+2-b)*z)
        t[-1,0,0]-=z
    elif c>0:
        z=1/(a+c+1-b)
        step(a,c-1,1,0,(c-2*b)*z)
        t[0,0,0]+=z
    elif a>=0:
        z=1/(a+1-b)
        step(a-1,0,1,-1,-(a+b)*z)
        t[0,-1,0]+=z
    elif a< -1:
        z=1/(a+1+b)
        step(a+1,0,-1,1,-(a+2-b)*z)
        t[-1,0,0]+=z
    else:t[0,0,1]=1/b
    return {k:q for k,q in t.items()if q}
@cache
def KTY(Y,h,c):
    t=defaultdict(R)
    for n in range(Y):
        for key,q in KT(h-Y-1+n,c).items():t[key]+=q*((-1)**n*comb(Y-1,n))
    return {k:q for k,q in t.items()if q}

def material(h):
    name,f,B,u,v,d=h
    out={};pre={}
    for (col,i,j,y,x),p in d.items():
        m=x+y-2*u-v
        if (m,y)not in pre:
            a0=poch(f,-2)*poch(m,1)*poch(v-m,2)/poch(v,3)
            pre[m,y]=[(a,b,k,shifted(a0*t))for (a,b,k),t in KTY(y,u+v,m-v).items()]
        A=i+j-B[5]+m-v
        H=-B[6]-u-v+y-2*m
        w=Series(p.coeffs(),prec=6)
        for a,b,k,t in pre[m,y]:
            z=(A-1,-A-H+B[2]+B[4]+y-1+a,j-1+b,i-1+a,-B[2],-B[4]-y-a-b)
            addterm(out,(z,k,col),w*t)
    print('uncancelled',len(out),usage(),flush=True)
    return compress(out,1),smooth(((-2,0,1),(1,0,1),(2,0,1),(3,0,-1)))

def ext(A,B):
    return [mat(lifted(a,b,5))for a,b in zip(A,B)]
def inverse5(A,B):
    # Laurent jet with rows in the order tau^2,tau^1,...,tau^-2.
    n=A.rows
    J=Mat(5*n,5*n)
    x=s.Symbol('x')
    right=(A+x*B).inv()
    @cache
    def fraction(t):
        num,den=s.cancel(t).as_numer_denom()
        def poly(p):return P([Q(str(i))for i in s.Poly(p,x).all_coeffs()[::-1]])
        a,d=poly(num),poly(den)
        j=next(i for i,q in enumerate(d.coeffs())if q)
        assert j<=1,(a,d)
        g=Series([0]*(1-j)+a.coeffs(),prec=6)/Series(d.coeffs()[j:],prec=6)
        return tuple(g[i]for i in range(6))
    for i in range(n):
        for j in range(n):
            if not right[i,j]:continue
            p=fraction(right[i,j])
            for q in range(5):
                for t in range(max(q-1,0),5):J[q*n+i,t*n+j]=p[t-q+1]
    return J
def erase(A,n):
    return Mat(A.tolist()[n:])
def stack(A,d=2):
    """Move the three retained Laurent layers inside each w-root."""
    V=A.tolist();n=4*d
    return Mat([V[(j+2)*n+d*i+k]for i in range(4)for j in range(3)for k in range(d)])
class C27(Kernel):
    def __init__(self,a,c):
        self.a=a;self.c=c
        I=s.eye(2);A0=s.Matrix([[0,0],[-1,-1]]);A1=s.Matrix([[0,0],[1,-1]])
        A=[s.zeros(2),3*I+A0,I+A1,I+A0,s.zeros(2),-A0-A1]
        B=[i*I for i in (a+c,-a-c,c,a,0,0)]
        Z=[lifted(x,y,3)for x,y in zip(A,B)]
        self.M=[None,tuple(map(mat,Z[2:])),tuple(map(mat,push(Z)))]
        self.w=ext(A[2:4],B[2:4])
        self.t=ext(push(A),push(B))
        self.C0=inverse5(A[2],B[2])
        self.C1=inverse5(A[3],B[3])
        self.L=inverse5(s.zeros(8),(a+c)*s.eye(8));self.H=inverse5(push(A)[1],push(B)[1])
    def initial(self,g):
        Y=[Mat([[0]]*4+[[x],[x]]+[[0]]*4)for x,y in g]
        ans=[]
        for k in range(5):
            V=moment(Y,self.w,k)
            C=columns(Y[k],{max(k-1,0):Q(1)})
            D=C+self.w[0]*V[0]+self.w[1]*V[1]
            A=V[0]+self.C0*C
            B=V[1]-self.C1*D
            assert not erase(self.w[0]*A+self.w[1]*B,2)
            x,y=single(A,k),single(B,k)
            h=Mat(40,1)
            for i in range(10):
                q=i//2*8+i%2
                h[q,0]=x[i,0];h[q+2,0]=y[i,0]
            ans.append(h)
        return ans
    def periods(self,g):
        Y=self.initial(g);K=[]
        for k in range(5):
            C=columns(Y[k],{max(k-1,0):Q(1)})
            V=moment(Y,self.t,k)
            D=C+sum((a*v for a,v in zip(self.t,V)),Mat(40,12))
            ans=[stack(V[0]+self.L*C),stack(V[1]-self.H*D),stack(V[2])]
            assert not sum((a*v for a,v in zip(self.M[2],ans)),Mat(24,12)),k
            K.append(Mat(sum((v.tolist()for v in ans),[])))
        return K

def project(M,raw,g,verbose=False):
    try:z=M.integrate(raw,verbose)
    finally:M.clear()
    print('contract',M.a,M.c,len(z),min((r.valuation()for r in z.values()if r.length()),default=10),flush=True)
    assert min((p.valuation()for p in z.values()if p.length()),default=9)>=1
    K=M.periods(g)
    total=defaultdict(Q)
    for (i,col),p in z.items():
        for n,r in enumerate(p.coeffs()[:6]):
            if not r:continue
            for l,w in enumerate(K[:6-n]):
                for j in range(12):
                    if w[i,j]:total[col,n+l-1,j]+=r*w[i,j]
    return {k:q for k,q in total.items()if q}
def solve27(h):
    st=time.monotonic()
    raw,g=material(h)
    print('compressed',len(raw),round(time.monotonic()-st,2),usage(),flush=True)
    total=defaultdict(Q)
    for a,c in PAIRS:
        for k,q in project(C27(a,c),raw,g).items():total[k]+=q/6
    print('done',round(time.monotonic()-st,2),usage(),flush=True)
    return {k:q for k,q in total.items()if q}
def main():
    for k in (3,2):
        for f,prefix in ((mirror,f'm_{k}'),(group,k)):
            for h in f(k,(TAG,)):
                print(prefix,h[0],len(h[-1]),flush=True)
                t=solve27(h)
                print(formula(t)['0'],flush=True)
                write(prefix,TAG,t)
if __name__=='__main__':main()
