"""Independent fixed-angle 5-body check of both 2+3 blocks in the convergent half-plane."""
import numpy as np, json
from scipy.special import beta,gamma,roots_jacobi
from v20cl import read,components,edges,raw,C,ctx,colors,results

def jac(n,a,b,unit=False):
    x,w=roots_jacobi(n,b-1,a-1)
    return (x+1)/2,w/w.sum() if unit else w*2**(1-a-b)

def direct(h,z,n,table):
    b=h-1;U=2*h+1
    coeff={}
    t,T=jac(n,h-2,h,False)
    T*=t**2/beta(h,h)
    u,W=jac(n,h-2,2*h-4,False)
    W*=u**2*(1-u)**4/beta(h,2*h)
    f,J=jac(n,h-2,h-2,False)
    J*=f**2*(1-f)**2/beta(h,h)
    # Dirichlet average for unmeasured triplet
    frac=np.array([u[:,None]+0*f,(1-u[:,None])*f,(1-u[:,None])*(1-f)])
    u0,K=jac(n,h-.5,h-.5,True)
    for e,entries in table.items():
        A,B=components(e)
        for ci,d,mstr,q,r in entries:
            m=list(map(int,mstr));v=q*b**d/r
            if 0 in A:
                i,j=next((i,j)for k,(i,j)in enumerate(edges)if i<2<=j and m[k])
                powers=[m[k]-e.count(1<<a|1<<b) for k,(a,b) in enumerate(edges) if a>=2]
                xj=sum(x for x,(a,c) in zip(frac,edges[-3:]) if j in (a,c))
                key=('pair',i)
                v*=np.sum((W[:,None]*J)*np.prod(frac**np.array(powers)[:,None,None],axis=0)*xj)/2
            else:
                i=next(i for k,(i,j) in enumerate(edges) if i<3<=j and m[k])
                key=(i,*(m[k]-e.count(1<<a|1<<b)for k,(a,b) in enumerate(edges) if a<3 and b<3))
                v/=2
            row=coeff.setdefault(key,{})
            row[e,colors[ci]]=row.get((e,colors[ci]),0)+v
    X,J=jac(n,U-2,U+2*h-4,False)
    J*=X**2*(1-X)**4
    V,L=jac(n,U-2,2*h-2,False)
    L*=V**2*(1-V)**2
    w,M=jac(n,2*h-2,h-1,False)
    M*=w**2*(1-w)
    V,L,w,M,t,T,c,K=[a.reshape([n if x==i//2 else 1 for x in range(4)]) for i,a in enumerate([V,L,w,M,t,T,2*u0-1,K])]
    cache=dict.fromkeys(coeff,0)
    for x,j in zip(X,J):
        y=(1-x)*V/(1-z*x);mass=(1-x)*(1-V)
        g=z*x*y;A=x-g;D=y-g
        weight=j*L/(1-z*x)**U
        Z=z*mass/((1-z*x)*(1-z*y))
        q=A*t*w
        r=D*(t+Z-2*t*Z-2*np.sqrt(t*(1-t)*Z*(1-Z))*c)*w
        W5=weight*M*T*K/(mass*(1-w)*(g+q+r)**2)
        cross=[A-q,D-r,w*mass]
        for key in coeff:
            if key[0]=='pair':cache[key]+=np.sum(weight*[A,D][key[1]]/g/mass**2)*beta(2*h,h)
            else:
                i,a,bb,d=key
                cache[key]+=np.sum(W5*cross[i]*g**a*q**bb*r**d)
    norm=(np.exp(-3*np.euler_gamma*b)/h*(gamma(h)/gamma(2*h))**3*(z*(1-z))**b/beta(h,h)/2)
    values={}
    for key,t in cache.items():
        for k,v in coeff[key].items():values[k]=values.get(k,0)+norm*v*t
    return values

def check(h,z,ns,table):
    ref=raw(C(str(h))-1,table,[str(z)],210)
    rows=[]
    for e,S in ref.items():
        for c,u in S[str(z)].items():
            rows.append(dict(shape=e,color=c,fuchs=float(u.real)))
    for n in ns:
        val=direct(h,z,n,table)
        for row in rows:
            q=val[row['shape'],row['color']]
            row[f'jacobi_{n}']=q
            row[f'rel_{n}']=abs(q/row['fuchs']-1)
        print(h,z,n,max(r[f'rel_{n}']for r in rows),flush=True)
    return dict(h=h,z=z,rows=rows)

if __name__=='__main__':
    ctx.prec=450;T=read()
    ans=[check(6.37,z,[10,15,21],T)for z in [.25,.5,.75]]
    (results/'v20cl_check.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
