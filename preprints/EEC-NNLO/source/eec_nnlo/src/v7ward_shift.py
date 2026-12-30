"""KZ pushforwards and contiguous reduction of every energy monomial of the common support."""
import v7ward_shared as a
import v7ward_z as zz
import numpy as np
from flint import fmpq as QQ,nmod_mat,fmpq_mat,acb,acb_mat
from math import comb
from functools import lru_cache
from collections import defaultdict

def matrices(h,P=0,Q=-7,U=-9,V=10,T=0,L=-1,J=-2):
    # Include the constant as a seventh component.
    r=zz.residues([-h,-h,-1],3*h-7,2*h-4)
    def ext(i,j):
        A=np.zeros((7,7),dtype=object)
        A[:6,:6]=r[i,j]
        return A
    E=np.eye(7,dtype=object)
    X,A,Y,H,D=ext(0,1),ext(1,1),ext(0,2),ext(2,2),ext(1,2)
    alpha=[(2*h+P)*E+A+H+D,(2*h+Q)*E+X+Y+D,L*E,J*E-Y-H-D]
    base=dict(w=(4*h+U)*E+D+alpha[2]+alpha[3],W=(2*h+V)*E,T=(-4*h+T)*E+H,
              z=D+alpha[3],Z=0*E)
    out=zz.push(alpha,base,{(0,2):[('w',-1)],(0,3):[('w',-1),('z',-1)],
             (1,2):[('W',1),('w',-1)],(1,3):[('T',1),('w',-1),('z',-1)],
             (2,3):[('Z',1),('w',-1),('z',-1)]})
    w=[out['w'],out['W'],out['T']]
    final=zz.push(w,dict(z=out['z']+out['T'],Z=out['Z']),
                  {(0,2):[('z',-1)],(1,2):[('Z',1),('z',-1)]})
    return alpha,w,(final['z'],final['Z'])

def cast(x,p=0):
    if p:return nmod_mat(np.asarray(x).tolist(),p)
    return fmpq_mat(np.asarray(x).tolist())
def project(h,p=0,V=10):
    # Drop each zero-root block with an integration-by-parts identity.
    A,W,Z=matrices(h,V=V)
    C=lambda x:acb_mat(np.asarray(x).tolist()) if isinstance(h,acb) else cast(x,p)
    def embedding(R):
        n=R[0].nrows();I=C(np.eye(n*(len(R)-1),dtype=int))
        top=-(R[0].inv()*C(np.hstack([s.tolist() for s in R[1:]])))
        return C(np.vstack([top.tolist(),I.tolist()]))
    A=list(map(C,A));B=embedding(A)
    def restrict(X):
        tmp=C(X)*B
        out=C(tmp.tolist()[7:])
        assert (B*out).overlaps(tmp) if isinstance(h,acb) else B*out==tmp
        return out
    W=[restrict(X) for X in W]
    D=embedding(W)
    G=C(np.kron(np.eye(3,dtype=object),np.asarray(B.tolist(),dtype=object)))*D
    Z0=[]
    for R in Z:
        tmp=C(R)*G
        rr=C(tmp.tolist()[35:56]+tmp.tolist()[63:84])
        assert (G*rr).overlaps(tmp) if isinstance(h,acb) else G*rr==tmp
        Z0.append(rr)
    return A,B,W,D,Z0,G

class Transfer:
    """A common 42-component basis. Exact rational or prime-field evaluation."""
    def __init__(self,h,z,p=0,V=10,vector=None,decomp=None):
        self.p=p
        z=self.z=z if p or isinstance(h,acb) else QQ(z)
        iz=self.iz=pow(int(z),-1,p) if p else 1/z
        C=lambda x:acb_mat(np.asarray(x).tolist()) if isinstance(h,acb) else cast(x,p)
        A,B,W,D,self.Z,self.G=project(h,p,V) if decomp is None else decomp
        self.V=V
        self.A=A;self.W=W
        self.units={n:C(np.eye(n,dtype=int)) for n in (7,21)}
        self.nonsingular=[]
        def split(B,d):
            return [C(B.tolist()[i:i+d]) for i in range(0,B.nrows(),d)]
        # H[m][k] - alpha^m shift with coefficient of (1/w)^k
        H=self.H=[]
        f=split(B,7)
        H.append([f[0]])
        prev=[[r] for r in f]
        for m in range(1,12):
            M=m*self.units[7]+A[0]+A[1]+A[2]+A[3]
            self.nonsingular.append(M.det())
            G=-M.inv()
            rhs=[[],[],[],[]];zero=0*f[0];pol=[]
            for k in range(m+1):
                b=prev[1][k] if k<m else zero
                c=prev[2][k-1] if k else zero
                d=iz*prev[3][k-1] if k else zero
                v=G*(A[1]*b+A[2]*c+A[3]*d)
                pol.append(v)
                for j,t in enumerate((b,c,d),1):rhs[j].append(v+t)
            H.append(pol);prev=rhs
        # w-power recurrence around w=1 avoids infinity resonance.
        U=self.U={};init=split(D if vector is None else D*vector,21)
        U[0]=init[0]
        f=init
        I=self.units[21]
        for m in range(1,11):
            M=W[1]-m*I
            self.nonsingular.append(M.det())
            a0=f[0]-f[1]
            a2=(pow(int(1-iz),-1,p) if p else 1/(1-iz))*(f[2]-f[1])
            a1=-M.inv()*(W[0]*a0+W[2]*a2)
            f=[a0,a1,a2]
            U[-m]=a0
        f=init
        for m in range(1,12):
            M=m*I+W[0]+W[1]+W[2]
            self.nonsingular.append(M.det())
            y=M.inv()*(W[0]*f[0]+(1-iz)*W[2]*f[2])
            f=[f[0]-y,-y,(1-iz)*f[2]-y]
            U[m]=f[0]
        self.cache={}
        self.wcache={}
    def integral(self,ex):
        # Returns the 7 rows at root pair (0,0) of each shifted connection.
        if ex in self.cache:return self.cache[ex]
        a,b,u,v,t,l,j=ex
        if b>-7:
            out=self.integral((a,b-1,u,v,t,l,j))-self.integral((a+1,b-1,u,v,t,l,j))
        elif l>-1:
            out=self.integral((a,b,u,v,t,l-1,j))-self.integral((a+1,b,u+1,v,t,l-1,j))
        elif j>-2:
            out=self.integral((a,b,u,v,t,l,j-1))-self.z*self.integral((a+1,b,u+1,v,t,l,j-1))
        elif t>0:
            out=self.integral((a,b,u,v,t-1,l,j))-self.z*self.integral((a,b,u+1,v,t-1,l,j))
        else:
            assert b==-7 and l==-1 and j==-2 and t==0
            if not 0<=a<len(self.H):raise ValueError("outside A2/B2 numerator support")
            out=None
            for k,mat in enumerate(self.H[a]):
                n=u+9-k
                assert n>=0 and n+v-self.V<=11,(n,a,u,v)
                if (n,v) not in self.wcache:
                    X=self.U[v-self.V]
                    for g in range(1,n+1):X+=((-1)**g*comb(n,g))*self.U[v-self.V+g]
                    self.wcache[n,v]=X
                part=mat*self.wcache[n,v]
                out=part if out is None else out+part
        self.cache[ex]=out
        return out

def coefficients(rows,h,z,p=0,V=10):
    # Keep all twenty rows separate, with z^c (1-z)^(b+M-D).
    # A common (1-z)^(2h) and the project normalisation are outside this table.
    T=Transfer(h,z,p,V)
    coeffs={}
    for i,data in enumerate(rows.values()):
        for key,r in data.items():
            ex=key[:7];c,v,s=key[7:]
            w=r(QQ(1-h))
            if p:
                w=int(w.numer())*pow(int(w.denom()),-1,p)%p
                w=w*pow(int(z),c,p)*pow(int(1-z),v,p)%p
            else:w=w*z**c*(1-z)**v
            if ex not in coeffs:coeffs[ex]=[[0]*7 for _ in rows]
            coeffs[ex][i][s]+=w
    out=cast(np.zeros((len(rows),42),dtype=int),p)
    for e,G in sorted(coeffs.items()):out+=cast(G,p)*T.integral(e)
    return T,out
