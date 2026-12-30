"""Period map for endpoint finite parts on [0,infinity] at generic b.
M_0 and M_infinity may both have a nontrivial nilpotent part.
"""
from v20ray import *
from v20mzv import MZV

def zero(a,b=None):return Mat(a,a if b is None else b)
def add(L,f,G,e=1):
    for t,k in facts(f):
        v=G*(e*k)
        L[t]=L[t]+v if t in L else v

class Stage:
    def __init__(self,D,order):
        self.D=D;self.order=order
        j=order[0];self.j=j
        t=ring().gens()[j];self.x0=fkey(t)
        n=self.n=next(iter(D.values())).nrows()
        root=sorted([f for f in D if deg(f)[j]and f!=self.x0])
        assert all(deg(f)[j]==1 for f in root)
        self.keys=[self.x0]+root
        self.F=[split(k,j)for k in self.keys]
        self.M=[D.get(k,zero(n))for k in self.keys]
        self.left=self.M[0];self.right=sum(self.M,zero(n))
        self.s=len(self.keys)
        self.P0,self.D0,self.r0=projector(self.left)
        self.P1,self.D1,self.r1=projector(self.right)
        self.flags=flags(self.F[1:],order[1:])
        self.q=self.s+int(self.r1>0)
        self.dim=self.q*n
        self.blocks=[Mat([[int(a*n+j==k)for k in range(self.dim)]for j in range(n)])for a in range(self.q)]
        self.H1=self.blocks[-1]if self.r1 else zero(n,self.dim)
        self.H0=self.H1-sum((M*R for M,R in zip(self.M,self.blocks)),zero(n,self.dim))

    def connection(self):
        n=self.n
        E={f:M for f,M in self.D.items() if deg(f)[self.j]==0}
        for (a,b),M in zip(self.F,self.M):add(E,a,M)
        R={f:join(*[M*Y for Y in self.blocks]) for f,M in E.items()}
        O=zero(n,self.dim)
        for i in range(self.s):
            def position(A):
                return join(*[A if j==i else O for j in range(self.q)])
            a,b=self.F[i]
            if i:
                B=position(self.H0)
                add(R,b,B,-1);add(R,a,B)
            for j in range(self.s):
                if j==i:continue
                B=position(self.M[j]*(self.blocks[i]-self.blocks[j]))
                add(R,delta0(self.F[i],self.F[j]),B)
                add(R,a,B,-1)
                add(R,self.F[j][0],B,-1)
        return R

    def boundary(self,C,Z):
        """Reg_{later -> 0} period from the lexicographic scales of t."""
        n=self.n;s=self.s
        F=C;Y=[zero(n,C.ncols())for _ in range(s)]
        past={0}
        for group in self.flags:
            assert all(t==1 for _,t in group),group
            present={i+1 for i,t in group}
            def layers(indices):
                return sum((self.M[j]for j in indices),zero(n))
            after=past|present
            F,W=Z.integrals(layers(past),-layers(after),F)
            for j in past:Y[j]+=W[0]
            for j in after:Y[j]-=W[1]
            past=after
        Y[0]+=self.D0*C
        q=self.D1*F
        V=join(*[y-q for y in Y],*([self.P1*F] if self.r1 else []))
        assert self.H0*V==self.P0*C
        return V
    def advance(self,C,Z,drop0=False):
        V=self.boundary(C,Z)
        start=self.n if drop0 else 0
        keep=range(start,self.dim)
        if drop0:V=rows(V,keep)
        if len(self.order)>1:
            D=self.connection()
            if drop0:
                for k,T in D.items():
                    A=rows(T,keep)
                    assert columns(A,range(start))==zero(A.nrows(),start)
                    D[k]=columns(A,keep)
            D,V,E=subspace(D,V)
        else:
            # Last degree-zero kernels are constants in the energy gauge.
            keys={k for k in self.D if not deg(k)[self.j]}
            for i,(a,b) in enumerate(self.F):
                for f in [a,*([b]if i else []),*[delta0((a,b),t)for t in self.F[:i]]]:
                    keys.update(k for k,v in facts(f))
            D={k:None for k in keys}
            _,V,E=subspace({},V)
        if drop0:E=join(zero(start,E.ncols()),E)
        self.E=E
        self.out=V
        self.outconn=D
        return D,V

def stages(I,p,ext,order,Z,verbose=False):
    D={u:exact(t)for u,t in initial(I,p,ext).items()}
    C=Z.base
    tab=[]
    for i,j in enumerate(order):
        layer=Stage(D,order[i:])
        if verbose:print('stage',j,layer.n,layer.s,layer.r0,layer.r1,layer.flags,flush=True)
        D,C=layer.advance(C,Z)
        if verbose:print('rank',C.nrows(),flush=True)
        tab.append(layer)
    return tab
if __name__=='__main__':
    Z=MZV(5)
    for I,p,J,path in [
        ((7,15),(),(3,11),(4,2,3,0)),((7,15),(4,),(3,),(11,4,3,2,0))]:
        print(I,p,J,flush=True)
        tab=stages(I,p,J,path,Z,True)
