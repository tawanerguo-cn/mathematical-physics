"""No-exchange H5 for the Abelian q qbar + 3g cut. Born dz a^3 FFF."""
from pathlib import Path
from functools import lru_cache
import json
import numpy as np
from mpmath import mp
ROOT=Path(__file__).resolve().parents[1]
def read(name):return json.loads((ROOT/'results'/(name+'.json')).read_text(encoding='utf8'))
def tree(z,nu,k=0,split=False):
    # Three-body Mellin transform of [rho H^k]^nu, rho=A B/H.
    from v9dipole import P
    @lru_cache(None)
    def I(i,j,k):
        a=3+i+j;b=3+i+k
        return z**i*(1-z)**j*mp.beta(a,b)*mp.hyp2f1(a,a,a+b,z)/2
    R=[mp.zero]*3
    for (p,q,r),c in zip(P,[2,1,1,0]):
        if not c:continue
        U=p+(k-1)*nu,q+nu,r+nu
        for j in range(3):R[j]+=c*I(*(U[j:]+U[:j]))
    return R if split else mp.fsum(R)
def moment(nu,i,j):
    a=1+i*nu;l=j*nu
    return nu*(2*mp.beta(a,l)-2*mp.beta(a,1+l)+mp.beta(a,2+l))
def kernels(z,b):
    g1=mp.exp(mp.euler*b)*mp.gamma(1+b)
    g2=mp.exp(2*mp.euler*b)*mp.gamma(1+2*b)
    Y=g1*g1/g2
    q=moment(b,0,2)
    qx=moment(b,1,2)
    q0=moment(b,-1,1)
    qt=moment(b,0,1)
    d=q-g2
    L0,L1,L2=[tree(z,b,i) for i in range(3)]
    S=2*(Y*g1*qt-g1*qx-g2*q0/2)
    I=2*g1*(Y*g1-g2)
    return [L0,L1,L2,-2*g1*g1,-2*d,
            L2*2*g1**4,L1*4*g1*g1*(qx-g2),
            L0*d*d,2*L0*(q0*q+S-I)]
def cauchy(fn,n=22,radius='.016',dps=36,count=5):
    assert n%2==0
    with mp.workdps(dps):
        L=[]
        for i in range(n//2+1):
            b=mp.mpf(radius)*mp.expjpi(mp.mpf(2*i)/n)
            L.append((b,fn(b),1 if i in [0,n//2]else 2))
        return np.array([[float(mp.fsum(q*mp.re(v[j]/b**k)for b,v,q in L)/n)for k in range(count)]for j in range(len(L[0][1]))])
@lru_cache(None)
def projection(z):
    return cauchy(lambda b:kernels(mp.mpf(str(z)),b))
def triple():
    from sympy import sympify
    return np.array([float(sympify(q))for q in read('v20puretri')['values']])
def mul(a,b):
    return np.convolve(a,b)[:5]
def insertion(z,GF):
    # G0,G1 are arrays with powers -2,...,2 and weights (rho_1 rho_2 H^k)^nu.
    G0,G1=np.array(GF,dtype=float)
    L,L1,L2,S,C,D,A,B,K=projection(z)
    out=dict(negS=mul(S,G1),negPairG=mul(C,G0),O_minus_D=D,
             negPairSoft=A,disjoint=B,tri_overlap=K,negTriR=-2*mul(L,triple()))
    out['sum']=np.sum(list(out.values()),axis=0)
    out['G_pole_error']=np.array([G0[:2]-[2*L[0],2*L1[1]-3*L[0]],
                                    G1[:2]-[2*L[0],2*L2[1]-3*L[0]]])
    return {k:v.tolist()for k,v in out.items()}
def merge(z,GF,R):
    out=insertion(z,GF)
    total=np.sum(list(R.values()),axis=0)
    return dict(z=z,real=R,total=total.tolist(),subtraction=out,
                H5_no_exchange=(total+out['sum']).tolist())
if __name__=='__main__':
    from v20purefour import evaluate
    print(json.dumps(insertion(.5,evaluate(.5,16)),indent=1))
