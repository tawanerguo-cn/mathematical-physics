"""Direct Cartesian spin and original angular-projection checks of the RR atlas."""
from v20ab_rrnode import ROOT,arb,json,det
from v20ab_build import bind
from v20ab_grid import primary,ring
from v20ab_pp import borntrace
import numpy as np
from math import prod
def original(z,p,plain,mixed):
    kind=p['kind'];M=p['M'];xi=list(map(float,p['xi']));bits=p['bits']
    r=[prod(x**u[i] for x,u in zip(xi,M))/(1 if i<{'PS':0,'SS':2}.get(kind,1) else 2) for i in range(len(xi))]
    H=[1-y if a else y for y,a in zip(r,bits)]
    J=det(tuple(map(tuple,M)))*prod(r)/prod(xi)
    q=1/(1+np.sqrt(1-z))
    if kind=='PS':
        w,v,t,l=H
        g=w*v;R=1-g*t;S=(1-t)*R
        A=w+z*(1-w)*(1-v)
        T=1-t*A
        c=1-2*(1-t)*(A-g)/(T*(1-g))
        jac=t**3*(1-g)*S*((1-z)*w+z*v)/T**2
    else:
        a,b,t=H[:3] if kind=='SS' else (H[0],None,H[1])
        X=q*a;D=1-z*X;Y=(1-X)/D;g=z*X*Y
        if kind!='SS':
            x=X*t;y=Y*t
            if kind=='GP':x,y=y,x
            m=(1-t)*(1-g*t)
            h=H[2];r=1-h
            v=plain(np.array([[x,y,z,r]]))[0][0 if kind=='PP' else 3]/h
            if kind=='PP':
                v-=8*borntrace(1-x,1-y,m,z*x*y)*np.log(z*m/(1-z+z*m))/m
            return v*J*q*t*(1-g)/D*(x*y)**2/(24*r)
        l=H[3]
        S=(1-t)*(1-g*t)
        c=1-b
    u=g*t*t
    E,k=t*(1+g)/2,t*(1-g)/2
    a=np.array([1-E-k*c,np.sqrt(S*(1-c*c)),0,(1-E)*c-k])/2
    b=np.array([1-E+k*c,-2*a[1],0,-(1-E)*c-k])/2
    K=np.array([E,0,0,k])
    p=K/2
    p[1]=np.sqrt(u)/2
    P=np.array([[a,b,p,K-p]])
    T=primary(P,u,*[np.array([x]) for x in (S,k,E,c)],np.array([l]),np.ones(1),mixed)
    if kind=='PS':return J*jac*2*ring(P[:,:1],K[None,:],u,T[0],z)[0]/(8*u)
    w=(1-z)*u/(z*k*k)
    B=T[1][0]
    coeff=w*(B[0,0]+B[1,1])/2+(1-w)*B[2,2]
    return J*q*t*(1-g)/D*(t*t*X*Y)**2*coeff/(8*u)
if __name__=='__main__':
    raw=json.loads((ROOT/'results/v20ab_rrnode.json').read_text(encoding='utf-8'))
    plain=bind(True,True);mixed=bind(True,False)
    out=[]
    for p in raw:
        a=original(.5,p,plain,mixed)
        b=float(arb(p['value']))
        err=abs(a-b)/(1+abs(b))
        out.append(dict(kind=p['kind'],bits=p['bits'],direct=a,formula=b,scaled=err))
    for kind in ('PP','PG','GP','PS','SS'):
        print(kind,max(v['scaled'] for v in out if v['kind']==kind))
    assert max(v['scaled'] for v in out)<1.e-9
    (ROOT/'results/v20ab_rrnode_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
