"""Finite transfer fraction for adjacent negative edges 02/03/12/13 and 23."""
from v20star import Star
from v20tree import *
class FractionChart(Star):
    single=True
    def __init__(self,I,p,J,sector=0):
        assert 4 in p
        super().__init__(I,p,J,0)
        g=self.g;v=g[11]
        if len(p)==1:
            z=g[2];t=2
        else:
            j,k,i=self.walk[0]
            t=7+j;z=g[k]+g[t]
        # Original variable t shifts by -W, both L_i and w_i are kept fixed.
        # W=z*v/(1+v) and dw*d(t_old) -> z/(1+v)^2 dv*dt.
        H=1+v
        A=g[t]*H-z*v
        def transf(f):
            M=max(q[t]+q[11]for q,c in f)
            p=self.S.constant(0)
            for q,c in f:
                n=list(q);n[t]=n[11]=0
                p+=self.S.from_dict({tuple(n):c})*(z*v)**q[11]*A**q[t]*H**(M-q[t]-q[11])
            return p,M
        self.change=transf
        self.jac=[(z,1),(H,-2)]
    def lean(self,T):
        # Keep only effective factors of the numerator table.
        G={};H={}
        for j,k in enumerate(self.K.keys):
            if self.D[k][0,0] or any(h[j]for h in T):
                u,m=self.change(k)
                G[j]=[(u,1),(1+self.g[11],-m)]
                for a,n in G[j]:expand(H,a,identity(1),n*int(self.D[k][0,0]))
        for a,n in self.jac:expand(H,a,sparse(1))
        for j in self.vars:expand(H,self.g[j],sparse(1))
        K=Set(H);z=K.product(self.jac)
        V={j:K.product(q)for j,q in G.items()}
        A=defaultdict(Rat)
        for h,w in T.items():
            t=z
            for j,m in enumerate(h):
                if m:t=mul(t,power(V[j],m))
            A[t[1]]+=w*t[0]
        self.D={k:exact(v)for k,v in H.items()}
        self.K=K
        self.axis=[K.lookup.get(fkey(t))for t in self.g]
        return super().lean({k:m for k,m in A.items()if m})
