"""Alternative C=7 reduction on (u,q)=(y0/(1-y0),y0*y1/((1-y0)*(1-y1))).
The entire simplex needs only four endpoint integrals in the alphabet (0,1).
"""
import json
from collections import defaultdict
from functools import lru_cache
from itertools import product
from time import perf_counter
import sympy as s
from v20rfsquare import Reduce,Q,results
from v20rfsquare_gen import at,seeds
from v20jetsquare_reduce import gauss_matrices,mat
from v20jetsquare_exact import outer,norm,periods,mult,expgen

def matrices():
    I=s.eye(2)
    U=(s.Matrix([[0,-2],[0,0]]),s.Matrix([[0,0],[2,-4]]))
    G=gauss_matrices(7)
    return tuple(s.kronecker_product(H+m*I,I)+s.kronecker_product(I,K)
                 for m,H,K in zip((1,-2),U,G))

def diff(i,j):
    """c_i-c_j evaluated at (0,1,q), as sign * q^r (1-q)^s."""
    assert i!=j
    if i<j:
        a,x,y=diff(j,i)
        return -a,x,y
    return {(1,0):(1,0,0),(2,0):(1,1,0),(2,1):(-1,0,1)}[i,j]

def shift(t,i,n=1):
    v=list(t);v[i]+=n
    return tuple(v)

class QReduce(Reduce):
    def __init__(self,cap=6,point=None):
        super().__init__(cap,point)
        self.T['q']=[mat(m)for m in matrices()]
    @lru_cache(None)
    def uform(self,t):
        """b int Phi prod (u+c_i)^t_i du as rational weights of [A,B]."""
        p=[i for i,x in enumerate(t)if x>0]
        n=[i for i,x in enumerate(t)if x<0]
        out=defaultdict(self.zero)
        def add(v,g=1,r=0,s=0):
            for (k,x,y),a in self.uform(v).items():
                out[k,x+r,y+s]+=a*g
        if len(n)>=2:
            i,j=n[:2]
            sign,x,y=diff(i,j)
            add(shift(t,i),sign,-x,-y);add(shift(t,j),-sign,-x,-y)
        elif (n and p) or len(p)>1:
            i=n[0]if n else p[0];j=p[0]if n else p[1]
            sign,x,y=diff(j,i)
            v=shift(t,j,-1)
            add(shift(v,i));add(v,sign,x,y)
        else:
            i=(n or p or [0])[0];k=t[i]
            if k==-1:
                o=self.one
                return ({(0,0,0):o} if i==0 else {(1,0,0):o} if i==1
                        else {(0,0,0):o,(1,0,0):-o})
            s0=(2,-2,-2)
            b=self.b
            f=-b/(k+1+(s0[i] if k<-1 else -2)*b)
            for j in range(3):
                if i==j:continue
                if k<-1:add(shift(shift(t,i),j,-1),f*s0[j])
                else:
                    sign,x,y=diff(i,j)
                    add(shift(t,j,-1),f*s0[j]*sign,x,y)
        return {k:v for k,v in out.items()if self.nonzero(v)}

    def simplex(self,table):
        stage=defaultdict(self.zero);out=defaultdict(self.zero)
        for (c,k,(x,y,r,u,v,w)),z in table.items():
            if not self.nonzero(z):continue
            assert v==0
            for (i,l,h),a in self.uform((r+y+u+1,-r-y-w-2,-x-y-u-2)).items():
                stage[c,2*i+k,x+l,y+h]+=a*z
        for (c,k,x,y),v in stage.items():
            if self.nonzero(v):
                for j,w in enumerate(self.one_dim('q',x,y,k)):out[c,0,j]+=v*w
        return {k:v for k,v in out.items()if self.nonzero(v)}

def qperiods(G,n):
    A=matrices()
    assert A[1].det()!=0
    # The finite boundary of A(q) must be supplemented by -b log(q).
    C=[s.Matrix([1,0,s.Rational(1,2),0]),s.zeros(4,1)]
    C.extend(s.Matrix([-(-2)**j*s.zeta(j),0,0,0])for j in range(2,n+1))
    def start(v):return s.Matrix([v[0]+2*v[2],0,v[2],0])
    J=[start(v)for v in C]
    assert all(A[0]*u==v for u,v in zip(J,C))
    for j in range(1,n+1):
        T=s.zeros(4,4)
        for word in product((0,1),repeat=j-1):
            m=s.eye(4)
            for k in word:m=m*A[k]
            T+=m*G((0,)+word)
        for l in range(n+1-j):J[l+j]+=T*C[l]
    return [v.applyfunc(s.expand)for v in J]

def transport(n=5,G=None):
    if G is None:G=periods(n)
    Y=qperiods(G,n);T=outer(7,G,n)
    P=mult(norm(7,n),expgen(lambda j:(-2)**j-2*(-1)**j,n))
    @lru_cache(None)
    def basis(j,k):
        return mult(mult([v[j]for v in T],[v[k]for v in Y]),P)
    def evaluate(D):
        out=[s.S.Zero]*(n+1)
        for (j,h,k),a in D.items():
            assert h==0
            S=mult(basis(j,k),[s.Rational(str(t))for t in a.coeffs()]+[0]*(n+1))
            for i,w in enumerate(S):out[i]+=w
        return [s.expand(t)for t in out]
    return evaluate

def check():
    tic=perf_counter()
    ref=json.loads((results/'v20rfsquare_N1_answer.json').read_text(encoding='utf8'))
    rows=seeds(1);R=QReduce(6);ev=transport()
    ans=[]
    for i in (45,46,47,48):
        f=ref['audit'][str(i)]
        I,J=tuple(f['I']),tuple(f['J'])
        for c,w in ref['by_group_b'][str(i)].items():
            t=at(1,I,J,int(c),R,rows)
            v=ev(t)
            diff=[s.expand(a-s.sympify(b))for a,b in zip(v,w)]
            assert not any(diff),(i,c,diff,v,w)
            ans.append(dict(i=i,c=int(c),b=list(map(str,v)),count=f['by_color'][c],
                            basis=[[j,k,list(map(str,a.coeffs()))]for (j,h,k),a in t.items()]))
            print('q',i,c,len(t),round(perf_counter()-tic,2),flush=True)
    data=dict(N=1,scope='C=7 from the cluster-first angular insertion and four-dimensional q system',
              total=sum(x['count']for x in ans),checks=len(ans),projections=ans)
    assert data['total']==62000 and data['checks']==14
    (results/'v20rfsquare_N1_q.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()

