"""Independent fixed-angle 4-body phase-space test, Gauss-Jacobi on x,v,t,c."""
import numpy as np
from scipy.special import roots_jacobi, beta, gamma
from v20rv import rows,read,raw,C,ctx,root
import json

def jacobi(n,a,b,normalized=True):
    x,w=roots_jacobi(n,b-1,a-1)
    if normalized:w=w/w.sum()
    else:w=w*2**(1-a-b)
    return (x+1)/2,w

def direct(b,z,n,tab):
    h=1+b
    U=2*h+1
    X,W=jacobi(n,U,U+h,False)
    v,V=jacobi(n,U,h,False)
    t,T=jacobi(n,h,h)
    c,K=jacobi(n,h-.5,h-.5)
    V=V[:,None,None]; v=v[:,None,None]
    T=T[None,:,None]; t=t[None,:,None]
    c=2*c-1
    D=rows(C(str(b)),tab)
    keys=list(D)
    colors=sorted({c for row in D.values() for c in row})
    coeff=np.array([[float(D[k][c].real) for c in colors] for k in keys])
    vals=np.zeros(len(keys))
    for x,w in zip(X,W):
        y=(1-x)*v/(1-z*x)
        p=z*x*y
        A=x-p; B=y-p; mass=(1-x)*(1-v)
        Z=z*mass/((1-z*x)*(1-z*y))
        q=A*t
        r=B*(t+Z-2*t*Z-2*np.sqrt(t*(1-t)*Z*(1-Z))*c)
        g=p+q+r
        weight=w/(1-z*x)**U *V*T*K
        cross=[A-q,mass]
        cache={}
        for j,key in enumerate(keys):
            term=weight*cross[int(key[-1])]
            for i,(s,d) in enumerate(zip([p,q,r,g],key[:-1])):
                if (i,d) not in cache:cache[i,d]=s**(-d[0]-b*d[1])
                term=term*cache[i,d]
            vals[j]+=np.sum(term)
    factor=(np.exp(-3*np.euler_gamma*b)*np.cos(np.pi*b)/h*(gamma(h)/gamma(2*h))**2
        *(z*(1-z))**b/beta(h,h)/2)
    return dict(zip(colors,vals@coeff*factor))
if __name__=='__main__':
    ctx.prec=228
    b=2.37
    T=read()
    z=.5
    ans={}
    for N in [15,24,36]:
        ans[f'direct_{N}']=direct(b,z,N,T)
        print(N,ans[f'direct_{N}'],flush=True)
    y=raw(C(str(b)),['.5'],126,T,True)['.5']
    ans['fuchs']={c:float(v.real) for c,v in y.items()}
    ans['rel']={c:abs(float(v.real)/ans['direct_36'][c]-1) for c,v in y.items()}
    print(ans['fuchs'],ans['rel'],flush=True)
    (root/'results/v20rv_check.json').write_text(json.dumps(dict(b=b,z=z,**ans),indent=1)+'\n',encoding='utf-8')

