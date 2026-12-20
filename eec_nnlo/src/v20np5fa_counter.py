"""Diagonal-order Mellin counterterms in the finite v20 H5 normalization."""
import numpy as np
from functools import lru_cache
from mpmath import mp
import sympy as s
from v20np5fa_kernels import load,save
from v20pure import cauchy,mul
from v9dipole import P
def tree(z,nu,i=0,j=0,k=0):
    @lru_cache(None)
    def I(x,y,f):
        a=3+x+y;r=3+x+f
        return z**x*(1-z)**y*mp.beta(a,r)*mp.hyp2f1(a,a,a+r,z)/2
    ans=mp.zero
    for (p,q,r),v in zip(P,(2,1,1,0)):
        if v:
            U=(p+nu*(k-1),q+nu*(1+i),r+nu*(1+j))
            for m in range(3):ans+=v*I(*(U[m:]+U[:m]))
    return ans
def inputs(key):return list(map(s.sympify,load(key)['values']))
@lru_cache(None)
def coeff(key):return [mp.mpf(str(w.evalf(45)))for w in inputs(key)]
def kernels(z,b):
    ev=lambda key:mp.polyval(list(reversed(coeff(key))),b)
    g=lambda j:mp.gamma(1+j*b)*mp.exp(j*b*mp.euler)
    g1=g(1);g2=g(2);G1=g1;G2=g2/2;G3=g(3)/3;Y=g1*g1/g2
    q=lambda i,j:b*(2*mp.beta(1+i*b,j*b)-2*mp.beta(1+i*b,1+j*b)+mp.beta(1+i*b,2+j*b))
    h=lambda i,j:2*b*(mp.beta(i*b,j*b)-2*mp.beta(1+i*b,1+j*b)+mp.beta(2+i*b,2+j*b))
    Q=q(0,2);J=h(2,2);dq=Q-g2;dj=J-2*g2
    L=tree(z,b)
    LA=2*tree(z,b,1);LAA=2*tree(z,b,2);LAB=tree(z,b,1,1)
    D=ev('soft')
    common=4*G1*((Y-1)*G2-G3)+4*G1*G2*(Y-2)-D/g2+2*G1*J+4*G1*G2
    def tri(p,r,m,key):
        joint=ev(key)-p(r-1,1)*(Q+J if r==0 else 2*J)
        outer=2*m*(Y*G1*p(r-1,2)-G1*p(r,3)-G2*p(r-1,1))
        inner=2*G2*(Y-2)*p(r-1,1)
        return joint-outer-inner+m*common+(4*g1*(Y*g1-2*G2) if m==2 else 0)
    Kq=tri(q,0,1,'tri_q');Kg=tri(h,2,2,'tri_g')
    return [-2*g1*g1,-2*dq-2*dj,
            4*g1**4*LAB+(4*g1**3*g2-D)*LAA,
            2*g1*g1*(q(0,3)+Q+h(3,2)-4*(G2+G3)+dj)*LA,
            dq*(dq+2*dj)*L,-2*Kq*L,-Kg*L,
            L,LA,LAA,LAB,Kq,Kg]
@lru_cache(None)
def projection(z):
    return cauchy(lambda b:kernels(mp.mpf(str(z)),b))
def predict(z):
    J=projection(z)
    L,LA=J[7:9]
    T=L[0];R=(LA[1]/2-L[1]);H=2*R-L[1]
    out=[]
    for a,b,c in ((1,1,1),(2,1,1),(1,1,2),(1,2,1)):
        t=2*(a+c)/(a*b*c)
        out.append([t*T,t*((a+b+c)*R-H)-(1.5/a+1.5/c+11/(3*b))*T])
    return np.array(out)
def calc(z,G):
    G=np.asarray(G,dtype=float)
    J=projection(z)
    terms={'minusS':mul(J[0],G[1:].sum(0)),'minusC4':mul(J[1],G[0]),
           'O_minus_D':J[2],'minusC3':J[3],'disjoint':J[4],'minus2Kq':J[5],'minusKg':J[6]}
    terms['sum']=sum(terms.values())
    terms.update(dict(L=J[7],Kq=J[11],Kg=J[12],G_poles=G[:,:2]-predict(z)))
    return {k:t.tolist()for k,t in terms.items()}
def run(z,n,m=3,az=1):
    key='%s_%d_%d_%d'%(z,n,m,az)
    G=load('four_'+key)['series']
    out=calc(z,G)
    print(key,'counter',out['sum'],'diff',np.array(out['G_poles']),flush=True)
    save('counter_'+key,dict(z=z,n=n,m=m,az=az,**out))
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        z,*opts=arg.split(',')
        run(float(z),*map(int,opts))
