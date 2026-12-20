"""Laurent algebra in the transverse-index derivative, on top of the b series."""
from v20backgap01_log import *
from v20rvjet_apush import addterm
def lift5(A,off=0):
    d=A.rows
    B=s.zeros(d*5)
    for i in range(5):
        for j in range(i,5):
            B[i*d:i*d+d,j*d:j*d+d]=A.applyfunc(lambda v:v.expand().coeff(S,j-i-off))
    return B
def invlift(A,p):
    X=A.inv(method='DM')
    def polynomial(z):
        if not z:return s.S.Zero
        u,v=s.cancel(z*S**p).as_numer_denom()
        t=s.Poly(v,S)
        assert t.nth(0)
        a=Series([Q(str(s.Poly(u,S).nth(i)))for i in range(5)],prec=5)
        w=a/Series([Q(str(t.nth(i)))for i in range(5)],prec=5)
        return sum(s.Rational(str(q))*S**k for k,q in enumerate(w.coeffs()))
    return lift5(X.applyfunc(polynomial))

def pack(rows):
    return [vert([v.applyfunc(lambda z:z.expand().coeff(S,j))for j in range(4,-1,-1)])for v in rows]

def axis(M,Y,p,cap):
    # Five consecutive Laurent coefficients, shifted down by p at the endpoint inverses.
    D=[lift5(x)for x in M]
    V=[mat(x)for x in D]
    L=invlift(M[0],p);R=invlift(M[1],p)
    sh=lift5(s.eye(M[0].rows)*S**p)
    src=[split(x)for x in Y]
    out=[]
    for n,y in enumerate(Y):
        J=regular(V,src,n)
        end=sum((A*v for A,v in zip(D,J)),y).applyfunc(s.expand)
        J=[sh*x for x in J]
        J[0]+=L*y
        J[1]-=R*end
        assert sum((A*v for A,v in zip(D,J)),s.zeros(y.rows,1)).applyfunc(s.expand).is_zero_matrix
        out.append([v.applyfunc(s.expand)for v in J])
    return out

@cache
def gg(num,den):
    return tuple(sum(x**j for x in num)-sum(x**j for x in den)for j in range(2,7))
@cache
def gin():
    f=reg(gg((1,S-1),(1-S,2*S-1)))
    H=reg(gg((1,1-S),(S,2-2*S)))
    return pack([s.Matrix([x,2*(y-x)])for x,y in zip(f,H)])
@cache
def gtot():
    G=gg((1,2-2*S,-2+2*S,2*S-1,1-S),(-1+2*S,3-2*S,1,S))
    return tuple(lift5(s.eye(1)*v)for v in reg(G))

class LogEngine(BoxEuler):
    def __init__(self,tag,d,e):
        self.tag=tag;self.d=d;self.e=e
        V=connection(tag,d,e)
        self.V=V
        W=[lift5(x)for x in V]
        self.M=[None,tuple(map(mat,W[2:])),tuple(map(mat,push(W)))]
    def periods(self,cap):
        Z=axis(self.V[2:4],gin()[:cap+1],1,cap)
        B=[]
        for a,b in Z:
            B.append(vert([vert([a[2*i:2*i+2,:],b[2*i:2*i+2,:],s.zeros(4,1)])for i in range(5)]))
        K=axis(push(self.V),B,2,cap)
        g=gtot()
        out=[]
        for n in range(cap+1):
            V=[]
            for k in range(3):
                A=sum((s.kronecker_product(g[j],s.eye(8))*K[n-j][k]for j in range(n+1)),s.zeros(40,1))
                # five regulator orders x four w roots -> four w roots x five orders
                V.extend(A[8*j+2*i:8*j+2*i+2,:]for i in range(4)for j in range(5))
            out.append(vert(V).applyfunc(s.expand))
        return out
    def run(self,raw,cap):
        st=monotonic()
        Z=raw.copy()
        for stage in (1,2):Z=grouped(stage,self,Z,False)
        print('IBP',self.tag,self.d,self.e,len(Z),round(monotonic()-st,2),flush=True)
        K=self.periods(cap-1)
        print('periods',self.tag,self.d,self.e,round(monotonic()-st,2),flush=True)
        C=defaultdict(lambda:s.S.Zero)
        for (p,i,(col,k)),v in Z.items():
            assert not p
            if not v.length():continue
            assert v.valuation()>=1
            for m,x in enumerate(v.coeffs()):
                if not x or m>cap:continue
                for n in range(cap-m+1):
                    C[k,col,n+m-6]+=K[n][i]*s.Rational(str(x))/4
        self.clear()
        return {k:s.expand(v)for k,v in C.items()if v}

if __name__=='__main__':
    install(865)
    for tag in sys.argv[1:]or ['A','C']:
        src=getw(tag,5)
        T=LogEngine(tag,1,5).run(src,5)
        print(tag,len(T),list(T.items())[:8],flush=True)
