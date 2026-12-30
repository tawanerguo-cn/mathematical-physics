"""Check the S2 reduction against independent spinor and trace formulae."""
from v20cmmix_real import *
from v20cmmix_interior import direct
from v20cmmix_s2 import sp,a,b,c,x,y
def proj3(r,s):
    D=1-r*s
    H=(1-r)*(1-s)/D;A=(1-r)*s/D;B=(1-s)*r/D
    C=6*H*A*B/((1-H)*(1-A)*(1-B))
    M=(2*H+A*A+B*B)/(A*B)
    return (1-r)*(1-s)*r*s*C*M/D**3
def check(n=6):
    from mpmath import mp
    mp.dps=55
    rows=qmc.Sobol(7,seed=247956).random_base2(n)*.8+.1
    s0=[]
    poly=sp.sympify(read('v20mixtri_kernel')[0])
    f=sp.lambdify((a,b,c,x,y),poly,'mpmath',cse=True)
    for Y,r,s,l,d,phi,psi in rows:
        w0=(1+d+2*np.sqrt(d)*np.cos(2*np.pi*psi))/(1+d-2*np.sqrt(d)*np.cos(2*np.pi*psi))
        p=1/(1+l);v=w0*w0/(l+w0*w0)
        Y,p,v,l,d,psi=map(mp.mpf,(Y,p,v,l,d,psi))
        xi=mp.sqrt(d)*mp.expjpi(2*psi)
        V=abs((1+xi)/(1-xi))**2
        v=V**2/(l+V**2);p=1/(1+l)
        tau=16*d*l/((1+l)*(l+V**2)*abs(1-xi)**4)
        sig=mp.sqrt(p*v*(1-p)*(1-v))
        X=1-Y
        num=-f(X*p,X*(1-p),Y*tau,X,Y*v)/(X*Y**4)
        expected=float(num/(sig*tau*(X+Y*tau)**2))

        bt=float(Y)*(1-s)
        q=point([1e-32,bt,l,d,r,s/(1-bt),phi,psi],True)[0,17]
        hard=proj3(r,s)
        s0.append(abs(q/hard-expected)/(1+abs(expected)))
    A=qmc.Sobol(8,seed=15143).random_base2(9)*.94+.03
    L=A.copy();L[:,2]=1.e-35
    T=L.copy();T[:,3]=1.e-35
    u=point(L,True);v=point(T,True)
    f=u[:,12]
    softmax=np.max(abs(u[:,[17,19]]-v[:,[17,19]]*f[:,None])/(1+abs(v[:,[17,19]])))
    B=A.copy();B[:,7]*=.5
    a0=batch(B,power=2.2,mode=1,prec=True)[:,2,-1]
    a1=direct(A,prec=True)
    compare=np.max(abs(a0-a1)/(1+abs(a0)))
    print('triple',max(s0),'soft',softmax,'full',compare)
    assert max(s0)<5e-11 and softmax<1e-12 and compare<1e-8
    return dict(triple=max(s0),triple_points=len(s0),softmax=softmax,full=compare,soft_points=len(A))
if __name__=='__main__':save('v20cmmix_s2_check',check())
