"""Push logarithmic residues over a positive half-line using active residue rows."""
import sympy as s
from functools import lru_cache
from collections import defaultdict
from flint import fmpq as Q, fmpq_mat as Mat
from v20rvjet_rat import mat,eye
from v20rvjet_period import sym
from v20jpent_linear import C,P,ident,names,degrees,X,Y,a,d,h,c,l
zero=C.constant(0)
def terms(A):
    if isinstance(A,dict):return A.items()
    return A
def monadd(*rows):
    T=defaultdict(int)
    for row in rows:
        for i,k in row:T[i]+=k
    return tuple(sorted((i,k)for i,k in T.items()if k))
def monscale(row,m):return tuple((i,k*m)for i,k in row if k*m)
def factor(p):
    if not p:raise ValueError('zero polynomial')
    u,L=p.factor()
    return Q(u),tuple(sorted((ident(q),int(k))for q,k in L))
def collect(A):
    V={}
    for p,M in terms(A):
        k,L=factor(p)
        for t,g in L:
            if t in V:V[t]+=M*g
            else:V[t]=M*g
    return {i:v for i,v in V.items()if v and not getattr(v,'is_zero_matrix',False)}
def show(A):return [(P[i],w)for i,w in A.items()]
def basis(B):
    if not B:return None,None
    R,d=B.rref()
    V=[];cols=[]
    for q in R.tolist()[:d]:
        cols.append(next(i for i,x in enumerate(q)if x))
        V.append(q)
    W=Mat(B.ncols(),d)
    for i,j in enumerate(cols):W[j,i]=1
    return Mat(V),W
def addmul(D,L,v):
    if not v:return
    for i,k in L:
        if i in D:D[i]+=v*k
        else:D[i]=v*k
def extend(M,d,offset):
    V=Mat(M.nrows(),d)
    for i,a in enumerate(M.tolist()):
        for j,x in enumerate(a):
            if x:V[i,j+offset]=x
    return V
def stack(L,n):
    return Mat([x for M in L for x in M.tolist()]) if L else Mat(0,n)
class Push:
    def __init__(self,A,name,extra=None,endpoint=None):
        self.name=name
        k=names.index(name);self.var=k
        x=C.gens()[k]
        if not isinstance(A,dict):A=collect(A)
        self.A={i:w if isinstance(w,Mat)else mat(w)for i,w in A.items()if w}
        n=self.n=next(iter(self.A.values())).nrows()
        if not isinstance(extra,dict):
            for p,B in extra or []:self.A.setdefault(ident(p),Mat(n,n))
            extra={str(p):B for p,B in extra or []}
        root=sorted((i for i in self.A if degrees[i][k]),key=lambda i:(P[i]!=x,str(P[i])))
        S={i:M for i,M in self.A.items()if i not in root}
        assert P[root[0]]==x
        self.ids=root
        self.poles=[P[i]for i in root]
        self.M=R=[self.A[i]for i in root]
        self.endpoint=endpoint
        self.pivot=q=next((i for i,m in enumerate(R)if m.rank()==n),None)if endpoint is None else -1
        if q is None:
            print('singular',name,n,[(str(P[k]),m.rank())for k,m in zip(root,R)],flush=True)
            raise ValueError(name)
        self.coef=[]
        for i,m in zip(root,R):
            p=P[i];A0=p.derivative(k);A1=p-x*A0
            assert not A0.derivative(k)
            t,L=factor(A0);addmul(S,L,m)
            self.coef.append((A0,A1,t,L))
        self.B=[];Z=[];off=0;self.offset=[]
        for i,M in enumerate(R):
            if i==q:
                self.B.append(None);Z.append(None);self.offset.append(-1)
                continue
            h=M
            if extra and str(P[root[i]])in extra:
                L=extra[str(P[root[i]])]
                h=stack([M,eye(n)if L is None else L],n)
                local=S.copy()
                for k0,V0 in enumerate(R):
                    if k0!=i:addmul(local,self.diff(i,k0)[1],V0)
                while True:
                    h0,_=basis(h)
                    h=stack([h0]+[h0*m0 for m0 in local.values()],n)
                    if h.rank()==h0.nrows():break
            B,W=basis(h)
            self.B.append(B);Z.append(W);self.offset.append(off)
            off+=B.nrows()
        self.d=off
        F=self.Y=[extend(W,off,j) if W else None for W,j in zip(Z,self.offset)]
        if q>=0:F[q]=-R[q].inv()*sum((m*f for m,f in zip(R,F) if f),Mat(n,off))
        self.bound=sum((m*f for m,f in zip(R,F)),Mat(n,off))
        self.J=Z
        by=[]
        for i,m in enumerate(R):
            if i==q:continue
            D=S.copy()
            row={k:G*F[i]for k,G in S.items()}
            for j,z in enumerate(R):
                if i==j:continue
                L=self.diff(i,j)[1]
                addmul(D,L,z)
                addmul(row,L,z*(F[i]-F[j]))
            if endpoint is not None:
                a0,a1,u,A=self.coef[i]
                if a1+a0*endpoint:
                    L=monadd(factor(a1+a0*endpoint)[1],monscale(A,-1))
                    addmul(row,L,self.bound)
            B=self.B[i]
            for h,V in D.items():
                err=(B*V)*(eye(n)-Z[i]*B)
                if err:raise ValueError(('not flat',name,self.poles[i],P[h],err.rank()))
            by.append((B.nrows(),{k:B*V for k,V in row.items()if V}))
        self.next={}
        for z in set().union(*(W.keys()for h,W in by)):
            M=stack([W.get(z,Mat(h,off))for h,W in by],off)
            if M:self.next[z]=M
        print('push',name,len(root),n,off,'pivot',P[root[q]] if q>=0 else None,'poles',[(str(P[k]),v.rank())for k,v in self.next.items()],flush=True)
    @lru_cache(None)
    def diff(self,i,j):
        a0,a1,u,A=self.coef[i]
        b0,b1,v,B=self.coef[j]
        w,Z=factor(a0*b1-b0*a1)
        return w/u/v,monadd(Z,monscale(A,-1),monscale(B,-1))
    @property
    def projected(self):return [(p,sym(B))for p,B in zip(self.poles,self.B)if B]
H=1+h
U=H*X+Y
S=1+X+Y
D0=(1+a)*U+H
D1=(1+a+h)*U+H
E=(1+a)*S-a
def det2():
    J=s.eye(2);I=s.eye(4)
    K=s.kronecker_product
    A=K(s.Matrix([[0,0],[-1,1]]),J)
    B=K(s.Matrix([[0,0],[1,-2]]),J)
    V=K(J,s.diag(0,2))
    W=K(J,s.Matrix([[0,0],[2,0]]))
    return [(X,4*I),(Y,4*I),(S,-8*I+A),(1+a,-I+A),(a,-A-B),
            (E,B),(U,-3*I+V),(h,V),(D0,2*I-V-W),(D1,W)]
def chain(A,order):
    out=[]
    for name in order:
        e=Push(A,name)
        out.append(e)
        A=e.next
    return out
if __name__=='__main__':chain(det2(),'YXh')

