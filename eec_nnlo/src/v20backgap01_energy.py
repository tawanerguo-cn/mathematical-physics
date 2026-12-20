"""Two coupled Euler periods. A 3-step lift takes FP at eta=tau*b before b expansion."""
from v20backgap01 import *
from v20rvjet_rat import s,mat,Mat
from v20rvjet_apush import BoxEuler,delta
from v20rvjet_astage import grouped
from v20rvjet_afinal import Gt,split,assemble
from itertools import product

def lift(M,c):
    return s.diag(*[M]*3)+s.kronecker_product(s.Matrix([[0,c,0],[0,0,c],[0,0,0]]),s.eye(M.rows))

def push(M):
    root=M[2:];d=M[0].rows
    F=[s.diag(*[v]*4)for v in (M[0]+M[4]+M[5],M[1],s.zeros(d))]
    for i in range(4):
        for j in range(4):
            if i==j:continue
            for k,c in enumerate(delta(1,i,j)[1]):
                if c:
                    F[k][d*i:d*(i+1),d*i:d*(i+1)]+=c*root[j]
                    F[k][d*i:d*(i+1),d*j:d*(j+1)]-=c*root[j]
    return F

def regular(mats,seeds,level):
    """The order-level regularized b*dlog moments, independent of endpoint inverses."""
    L=len(mats);d=mats[0].nrows()
    reg0=[defaultdict(lambda:Mat(d,1))for _ in range(L)]
    for n in range(level):
        for c0,x in seeds[level-n-1].items():
            if not x:continue
            for w in product(range(L),repeat=n):
                q=x
                for k in reversed(w):q=mats[k]*q
                if not q:continue
                for i in range(L):
                    p=Gt((i,)+w)
                    if p:reg0[i][c0*p]+=q
    return [assemble(z,d)for z in reg0]
def vert(V):return s.Matrix.vstack(*V)
def inverse_axis(B,c,Q0,d):
    # B is diagonalizable with spectrum contained in {0,p}.
    p=next((B[i,i]for i in range(d)if B[i,i]),1)
    P0=B/p
    assert P0**2==P0
    P1=s.eye(d)-P0
    a,b,e=[Q0[d*i:d*(i+1),:]for i in range(3)]
    return vert([P1*a/c+P0*(b/p-c*e/(p*p)),P1*b/c+P0*e/p,P1*e/c])

class Energy(BoxEuler):
    def __init__(self,tag,par):
        self.tag=tag
        self.par=par
        a,c=par
        d=2 if tag=='E'else 1
        self.d=d
        A=[s.zeros(d)for _ in range(6)]
        A[1]=2*s.eye(d)
        if tag=='C':A[2]=2*s.eye(d)
        if tag=='E':
            A[1]=s.Matrix([[2,-1],[0,3]])
            A[2]=s.Matrix([[0,1],[0,1]])
            A[3]=s.Matrix([[0,-1],[0,1]])
            A[5]=s.diag(2,0)
        self.raw=A
        M=[lift(z,c0)for z,c0 in zip(A,(a,-a,a-c,c,0,0))]
        self.Z,self.T=M[2:],push(M)
        self.M=[None,tuple(map(mat,self.Z)),tuple(map(mat,self.T))]
    def init(self,cap):
        # Real coefficients are stacked as tau^1, tau^0, tau^-1.
        # Regular integrals begin stacked as tau^2, tau^1, tau^0.
        d=self.d
        a,c=self.par
        V=vert([s.zeros(2*d,1),s.ones(d,1)])
        S=[split(V)]+[{}]*cap
        out=[]
        for n in range(cap+1):
            R0,R1=regular(self.M[1][:2],S,n)
            start=V if n==0 else s.zeros(3*d,1)
            end=(start+self.Z[0]*R0+self.Z[1]*R1).applyfunc(s.expand)
            Y0=vert([R0[d:,:],s.zeros(d,1)])+inverse_axis(self.raw[2],a-c,start,d)
            Y1=vert([R1[d:,:],s.zeros(d,1)])-inverse_axis(self.raw[3],c,end,d)
            y=vert([Y0,Y1,s.zeros(6*d,1)]).applyfunc(s.expand)
            assert (self.Z[0]*Y0+self.Z[1]*Y1).applyfunc(s.expand).is_zero_matrix
            out.append(y)
        return out
    def periods(self,cap=4):
        d=self.d
        a,c=self.par
        Y=self.init(cap)
        rem=[];seeds=[]
        for y in Y:
            # M_t(0) restricted to the actual start vector acts as a*tau.
            r=y/a
            v=self.T[0]*r
            direct=vert([vert([y[j*d+d:j*d+3*d,:],s.zeros(d,1)])for j in (0,3,6,9)])
            assert (v-direct).applyfunc(s.expand).is_zero_matrix
            seeds.append(split(v));rem.append(r)
        T1=self.T[1].inv()
        rows=[]
        for level in range(cap+1):
            H=regular(self.M[2],seeds,level)
            H[0]+=rem[level]
            end=sum((m*x for m,x in zip(self.T,H)),s.zeros(12*d,1)).applyfunc(s.expand)
            H[1]-=T1*end
            assert sum((m*x for m,x in zip(self.T,H)),s.zeros(12*d,1)).applyfunc(s.expand).is_zero_matrix
            rows.append(vert(H).applyfunc(s.expand))
        return rows
    def integrate(self,raw,verbose=False):
        Y={(p,i,g):cv(v)for (p,i,g),v in raw.items()if v}
        for stage in (1,2):Y=grouped(stage,self,Y,verbose)
        assert all(not p and w.valuation()>=1 for (p,i,g),w in Y.items()if w.length())
        return {(i,g):v for (p,i,g),v in Y.items()if v.length()}
def merge(raw):
    # Averaging over all six regulator assignments is invariant under 1<->2.
    out=defaultdict(dict)
    for (tag,par),terms in raw.items():
        for key,val in terms.items():put(out[tag],key,val)
    return {k:{i:v for i,v in x.items()if v}for k,x in out.items()}
def contract(z,K,cap):
    # cv scales by b^3, each of the two energies by b.
    C=defaultdict(lambda:s.S.Zero)
    pre={}
    for (i,(col,G)),v in z.items():
        for n,p in enumerate(v.coeffs()):
            if not p or n>cap+1:continue
            assert n>=1
            for m in range(cap+2-n):
                if (i,G,m)not in pre:pre[i,G,m]=s.expand(sum(reg(G)[j]*K[m-j][i]for j in range(m+1)))
                C[col,n+m-5]+=s.Rational(str(p))*pre[i,G,m]
    return {k:s.expand(x)for k,x in C.items()if x}
def export(C,cap):
    return {color:{j:str(C.get((i,j),0))for j in range(-4,cap-3)}for i,color in enumerate(colors)}

if __name__=='__main__':
    install(865)
    for k0 in sys.argv[1:]or ['G','C','E']:
        t0=monotonic()
        E=Energy(k0,(1,-1))
        K=E.periods()
        print(k0,len(K),K[0].rows,K[0][0],K[1][0],K[2][0],monotonic()-t0,flush=True)

