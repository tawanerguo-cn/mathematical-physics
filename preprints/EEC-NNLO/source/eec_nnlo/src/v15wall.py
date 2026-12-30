"""Analytic Chebyshev-Jacobi series of the whole J_D/u^2, including finite term.
u=-epsilon. Result order -4,...,0. No other walls or genuine RR included."""
from v14wall import cols,root,json
import numpy as np
from math import pi
from functools import lru_cache
from scipy.fft import dct
from scipy.special import zeta,polygamma,beta
# (a0,a1,b1) means x^(a0+a1*u-1)(1-x)^(b1*u).
charts=[
 ((1,4,0),(0,2,0),(0,2,2)),
 ((1,4,0),(1,4,0),(0,2,2)),
 ((1,4,0),(0,2,0),(0,2,2)),
 ((1,4,4),(1,0,0),(0,2,0)),
 ((1,4,4),(2,4,0),(1,2,0)),
 ((1,4,4),(2,4,0),(1,0,0))]
def exps(l):
    y=[1.]
    for j in range(1,len(l)):
        y.append(sum(i*l[i]*y[j-i] for i in range(1,j+1))/j)
    return np.array(y)
def normal():
    return exps([0,0]+[(-1)**j*(1-2**(j+1))*zeta(j)/j for j in range(2,5)])
@lru_cache(None)
def weights(n,key):
    # Values ordered x=1 -> x=0. Moments factor out any 1/u.
    p,r,s=key;h=max(p,1);den=p+1
    q=np.zeros((5,n+1),np.longdouble)
    fac=1/r if p==0 else 1/p
    log=[0.]
    for j in range(1,5):
        from math import factorial
        log.append((r**j*polygamma(j-1,h)+s**j*polygamma(j-1,1)
                    -(s+r)**j*polygamma(j-1,den))/factorial(j))
    q[:,0]=exps(log)*fac
    for k in range(n):
        i=max(0,k-1)
        q[:,k+1]=2*(p-1)*q[:,k]+(k-den)*q[:,i]
        q[1:,k+1]+=2*(r-s)*q[:-1,k]-(r+s)*q[:-1,i]
        # k=0 has mu_{-1}=mu_1
        if k==0:
            q[:,1]=(p-1)*q[:,0]
            q[1:,1]+=(r-s)*q[:-1,0]
        for j in range(5):
            if j:q[j,k+1]-=(r+s)*q[j-1,k+1]
            q[j,k+1]/=k+den
    W=dct(q,type=1,axis=1)/n
    W[:,[0,-1]]/=2
    if p==0:W[0,:]=0;W[0,-1]=1/r
    return np.array(W,float)
@lru_cache(None)
def nodes(n):
    return np.cos(np.arange(n+1)*pi/(2*n))**2
def geometry(z,c,X,Y,R):
    d=1-z
    if c==0:t=X/2;w=t*Y;r=R
    if c==1:w=X/2;t=w*Y;r=R
    if c==2:t=1-X/2;w=Y/2;r=R
    if c==3:t=X;w=1-Y/2;r=R/2
    if c==4:t=X;w=1-Y/2;r=1-Y*R/2
    if c==5:t=X;w=1-Y*R/2;r=1-Y/2
    h=1-t;L=1-z*t;H=z*t*h/L;J=d*t/L;K=h
    B=L+z*t*r;A=d+z*h*r*w
    C=d*t+w*h*B
    if c==0:p=h*h*(1-r*w)/(4*(d+Y*h*B));jac=.5
    if c==1:p=h*h*(1-r*w)/(4*(d*Y+h*B));jac=.5
    if c==2:p=t*t*(1-r*w)/(8*C);jac=.5
    if c==3:p=w*(1-r)*(1-r*w)/(2*C);jac=.5/w
    if c>=4:p=w*r*(1+R-Y*R/2)/(4*C);jac=1/(4*r*w)
    y=np.log(z*d)+2*np.log(p*A*B/(L*L))
    def N(a,b,c,v):
        return (v*(2*a+b*b+c*c),v*(b+c)**2)
    return y,jac,r*(1-r),r*w*(1-r*w),N(H,J,K,t*h/(d*L*L)),N(K,H,J,h/(z*d*L)),N(J,K,H,t/(z*L**2))
def series(z,c,orders):
    deg=sum(p==0 for p,r,s in charts[c])+2
    m=deg+1
    X,Y,R=[nodes(n) for n in orders]
    U,V,W=[weights(n,key)[:m] for n,key in zip(orders,charts[c])]
    # integrate each tensor interpolant by exact moments; batch in first variable
    out=np.zeros((3,5))
    step=max(1,150000//len(Y)//len(R))
    for i in range(0,len(X),step):
        x=X[i:i+step,None,None]
        y,j,A,B,H,K,J=geometry(z,c,x,Y[None,:,None],R[None,None,:])
        v=[U[k,i:i+step,None,None] for k in range(m)]
        for w in [V[:,None,:,None],W[:,None,None,:]]:
            v=[sum(v[k-l]*w[l] for l in range(k+1)) for k in range(m)]
        w=[1]
        for k in range(1,m):w.append(w[-1]*y/k)
        v=[sum(v[k-l]*w[l] for l in range(k+1))*j for k in range(m)]
        def add(a,N,P,Q):
            # dot v and the few polynomial coefficients in u
            for b,n in enumerate(N):
                for l,p in enumerate(P):
                    for g,q in enumerate(Q[:m-b-l] if b+l<m else []):
                        h=b+l+g
                        t=n*p*q
                        for k in range(m-h):
                            out[a,k+h+5-m]+=np.sum(v[k]*t)
        def q(a):return 2-3*a,a
        def g(a):return [2*(1-a)**2]
        # compute f multiplied by 1+u
        def f(a):return 2*a-4*a*a,2*a
        add(0,H,q(A),q(B));add(1,K,g(A),q(B));add(1,J,g(B),q(A))
        add(2,K,f(A),q(B));add(2,J,f(B),q(A))
    out[2]=np.convolve(out[2],[1,-1,1,-1,1])[:5]
    return out
def analytic(z,n=32):
    if not 0<z<1:raise ValueError('open angle only')
    rows=np.zeros((6,5))
    for c in range(6):
        orders=(n,n,n) if type(n)==int else n[c]
        rows[[0,1,3]]+=series(z,c,orders)
    return np.array([np.convolve(r,normal())[:5] for r in rows])
if __name__=='__main__':
    import time
    ref=json.loads((root/'results/v14wall.json').read_text())['points']
    for z in [.5,.01,.9,.99]:
        target=np.array(ref[str(z)]['ordered50'])
        for n in [12,20,32,48,72,104,150]:
            start=time.time()
            b=analytic(z,n)
            e=np.max(abs(b-target)/(1+abs(target)),axis=0)
            print(z,n,time.time()-start,e,flush=True)
            if e.max()<1.e-9:break
