"""Numerical checks independent of the dlog residues and b-series projection."""
import math,json
import numpy as np
from scipy.special import roots_jacobi,beta,gamma
from v20jetF import table,circle,val_orth,results,ctx,R
import v20jetF_ang as F

def jac(n,A,B):
    y,w=roots_jacobi(n,B-1,A-1)
    return (1+y)/2,w/w.sum()

def gaussian(D,n,x,b,N):
    """Covariance updates with the original 6x6 Gram matrix of the edge vectors."""
    h=1+b
    pairs=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
    E=np.eye(4)
    c=np.array([E[i]-E[j]for i,j in pairs])
    V=(c/x)@c.T
    M=V.copy()
    weights=1.
    pref=1.
    poles=[i+1 for i,d in enumerate(D) if d<0]
    powers=[i+1 for i,d in enumerate(D) for t in range(max(d,0))]
    for i in poles:
        p=-D[i-1]
        t,w=jac(N,p,h-p)
        weights=np.multiply.outer(weights,w)
        W=np.outer(V[i],V[i])/V[i,i]
        M=M[...,None,:,:]-t[:,None,None]*W
        pref*=V[i,i]**(-p)*gamma(h-p)/gamma(h)
    e=n-3*h-sum(D)
    Z=M[...,0,0]
    pref=pref*gamma(h+e)/gamma(h)*Z**e
    def poly(t):
        G=M-t*M[...,0,None,:]*M[...,0,:,None]/Z[...,None,None]
        if not powers:return 1.
        if len(powers)==1:return h*G[...,powers[0],powers[0]]
        i,j=powers
        return h*h*G[...,i,i]*G[...,j,j]+h*G[...,i,j]**2
    # The last beta moment is continued algebraically when h+e<=0.
    a=poly(0)
    y=a-e*(poly(1)-poly(-1))/(2*h)+e*(e-1)*(poly(1)+poly(-1)-2*a)/(2*h*(h+1))
    return np.sum(weights*pref*y)

def projected(D,n,x,b,N):
    q=x[0]+x[2]
    r=x[1]+x[3]
    R0=1/(q*r)
    A=r*x[2]/x[0]
    B=q*x[3]/x[1]
    t,w=jac(N,b,1.)
    K=(A*B)**b
    E=K*(1+A+B)**(-3*b)
    U=K*np.sum(w*(1+A+B*t)**(-3*b))
    V=K*np.sum(w*(1+A*t+B)**(-3*b))
    W=K*np.sum(w[:,None]*w*(1+A*t[:,None]+B*t)**(-3*b))
    ans=0.
    for (g,a,c,u,v,k,j,l),e in F.angular(n,D).items():
        ans+=float(e[0])*(E,U,V,W)[g]*A**a*B**c*(1+A)**u*(1+B)**v*(1+A+B)**k*q**j*r**l
    return (ans*gamma(1-2*b)/gamma(1+b)*R0**(n-3-3*b)/K*(A+r)**(2*D[0])*(B+q)**(2*D[3])/b**2)

def check_shared():
    items={(n,F.oriented(J,x,d)[1]) for n,J,x,d,*z in table(False)}
    tests=[]
    for num,den in ((9,8),(21,16)):
        b=num/den
        F.b=F.S([F.Q(num,den)])
        F.h=1+F.b
        F.seed={(0,0,0,0,0,0):F.b**2}
        for f in (F.angular,F.beta_powers,F.both,F.leg):f.cache_clear()
        for x in ((.21,.34,.31,.14),(.43,.14,.08,.35)):
            for n,D in sorted(items):
                p=gaussian(D,n,np.array(x),b,38)
                u=projected(D,n,x,b,38)
                tests.append(dict(n=n,D=D,x=x,b=b,reference=p,candidate=u,
                                  scaled=float(abs(u-p)/(1+abs(p)))))
    return tests

def check_orth():
    ctx.prec=202
    ref=json.loads((results/'v20jetF.json').read_text(encoding='utf8'))
    V=circle(list(table()),val_orth,18,'.018',132)
    out=[]
    for t in ref['orthogonal']:
        k=t['n'],t['J'] if type(t['J'])==str else tuple(t['J'])
        d=max(float(abs(x-R(y))/(1+abs(x))) for x,y in zip(V[k],t['numeric']))
        out.append(dict(n=k[0],J=k[1],scaled=d))
    return out

if __name__=='__main__':
    ortho=check_orth()
    shared=check_shared()
    print('orthogonal',max(r['scaled'] for r in ortho))
    print('shared',len(shared),max(r['scaled'] for r in shared))
    print(sorted(shared,key=lambda t:-t['scaled'])[:3])
    (results/'v20jetF_check.json').write_text(
        json.dumps(dict(orthogonal=ortho,shared=shared),indent=1)+'\n',encoding='utf8')
