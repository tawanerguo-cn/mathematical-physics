"""Geometrically convergent SS finite integral at z=1/2, six angular functions."""
import numpy as np
import json,sys,time
from functools import lru_cache
from v20ab_sspoly import charts,ROOT,det
from v20ab_fastmom import matrix,nodes
from v20ab_rrnode import node,ctx
from math import prod
@lru_cache(None)
def tables(high=False):
    name='v20ab_sspoly'+('H' if high else '')
    meta=json.loads((ROOT/f'build/{name}.json').read_text(encoding='utf-8'))
    with np.load(ROOT/f'build/{name}.npz') as f:
        return meta,{k:v for k,v in f.items()}

def poly(tab,eta,M,f,wide=False):
    E=tab[:,:4].astype(int)@np.asarray(M).T
    shape=E.max(0)+1
    p=np.argsort(-shape)
    E=E[:,p]
    dtype=np.longdouble if wide else np.float64
    v=np.zeros(shape[p],dtype=dtype)
    v[tuple(E.T)]=np.asarray(tab[:,4],dtype=dtype)*dtype(f)**tab[:,0].astype(int)
    for k in p:
        n=len(eta[k])
        A=eta[k].astype(dtype)[:,None]**np.arange(shape[k])[None,:]
        a=A@v.reshape(shape[k],-1)
        v=np.ascontiguousarray(a.reshape((n,)+v.shape[1:]).transpose(1,2,3,0))
    return v.transpose(np.argsort(p))

def integrand(bits,e,eta,wide=False,high=False,lift=None,angle=None):
    dtype=np.longdouble if wide else np.float64
    if angle is None:
        alpha=np.sqrt(dtype(2))-1
        meta,table=tables(high)
        P=1;Q=2
    else:
        from v20ab_allss import parse,tables as angled,reverse
        f=parse(angle);P=f.numerator;Q=f.denominator
        if Q>10000:P,Q=angle,1.
        alpha=np.sqrt(dtype(1-angle))/(1+np.sqrt(dtype(1-angle)))
        meta,table=angled(angle)
    M=e['M']
    par=[eta[i].astype(dtype).reshape(tuple(len(eta[i]) if i==k else 1 for k in range(4))) for i in range(4)]
    rad=[prod(p**m[i] for p,m in zip(par,M)) for i in range(4)]
    a,j,t0,l0=rad
    J=det(M)*prod(rad)/prod(par)
    J*=2/((1+j)*(1+t0)*(1+l0))**2
    psi=alpha*a
    du=Q-P+P*psi
    g=P*psi*(1-psi)/du
    d=1-g
    r=j/(1+j);rbar=1/(1+j)
    if high:r,rbar=rbar,r
    t=1/(1+t0) if bits[0] else t0/(1+t0)
    s=t0/(1+t0) if bits[0] else 1/(1+t0)
    l=1/(1+l0) if bits[1] else l0/(1+l0)
    h=l0/(1+l0) if bits[1] else 1/(1+l0)
    S=s*(1-t*g);u=t*t*g
    a1=g+d*r;b1=g+d*rbar
    A=t*(g*s+d*r);B=t*(g*s+d*rbar)
    G=t*t*d*d*r*rbar
    E=t*g+h*(g*s+d*r)
    V=t*b1+l*(A+S)
    dE=t*E;dD=u*V
    C=B+l*A
    mD=u+C/2;mE=mD+h*(A+S/2)
    c=u*u+u*C+(B*B+(l*A)**2)/2+l*G+h*A*mD+h*S*(u+B)/2
    atoms=dict(t=t,d=d,E=E,V=V,k=1+g,a=a1,b=b1,l=l,md=2*mD/t,me=2*mE)
    pre=J*alpha*t**3*g*d*Q**3/(8*P**2*du)
    cols={}
    for key,item in meta.items():
        blob=table[key+str(bits[0])+str(bits[1])] if angle is None else reverse(table[key],item['generators'],[high,*bits])
        val=poly(blob,eta,M,alpha,wide)
        den=float(item['Q'])*prod(atoms[k]**i for k,i in item['den'].items())
        den=den*prod(v**a for v,a in zip([du,1+j,1+t0,1+l0],item['generators']))
        cols[key]=val*pre/den
    base=cols['const']
    rates=e['chi']
    logs={}
    for k,name,v in [('L24','a',t*t*a1*a1/dE),('L26','b',t*t*b1*b1/dD)]:
        base+=cols[k]*np.log(v)
        logs[name]=cols[k]
    for k,name,chi,mu,dep in [('S4','EE',dE/mE**2,mE,2),('S6','D',dD/mD**2,mD,3),
                               ('J4161','op',dD*dE/c**2,c,0)]:
        z=np.maximum(0,1-chi)
        v=np.sqrt(np.maximum(z,.00001))
        phi=(np.log1p(v)-np.log(chi)/2)/v
        for j in range(dep):phi=(phi-dtype(1)/(2*j+1))/np.maximum(z,.00001)
        if high or angle is not None:
            mask=z<.18
            if np.any(mask):
                p=z[mask];f=0
                for j in range(22,-1,-1):f=f*p+1/(2*(j+dep)+1)
                phi[mask]=f
        q=cols[k]/mu**(2*dep+1)
        base+=q*phi
        if lift is not None:
            m,damp=lift
            c0=[1]
            for i in range(1,m+1):c0.append(c0[-1]*(i-1+dep+.5+damp)/i)
            f=0
            for j in reversed(c0):f=f*chi+j
            logs[name]=-q/2*f*z**damp
        else:logs[name]=-q/2/v**(2*dep+1)
    return base,[sum(rates[n][i]*f for n,f in logs.items()) for i in range(4)],u

def check():
    errs=[]
    with ctx.workdps(70):
        for bits,e in charts():
            b=[0,0,*bits]
            M=e['M']
            eta=np.array([[.348],[.411],[.592],[.677]])
            a,D,u=integrand(bits,e,eta)
            rad=np.prod(eta**np.array(M),axis=0)
            alpha=np.sqrt(2)-1
            psi=alpha*rad[0]
            X=2*psi/(1+psi)
            original=[X*(1+1/np.sqrt(2))]+[2*x/(1+x) for x in rad[1:]]
            w=np.exp(np.linalg.solve(np.array(M).T,np.log(original)))
            jac=np.prod(w/eta[:,0])/np.prod(1+np.array([psi,*rad[1:]]))
            for shift in [[0]*4,[1,-2,3,4]]:
                v,f=node('SS','.5',b,M,w,shift)
                diff=abs(float((a+sum(x*h for x,h in zip(shift,D))).item())-float(f)*jac)/(1+abs(float(f)*jac))
                errs.append((diff,b,M,float(a.item()),float(f)*jac))
    print(max(errs))
    return max(errs)

def run(n,scale=1,wide=False,report=False,high=False,lift=None,plain=False,plus=True,power=1,selected=None):
    x=nodes(n)
    t0=time.time()
    rows=[]
    for j,(bits,e) in enumerate(charts(high)):
        if selected is not None and j not in selected:continue
        sc=np.broadcast_to(np.asarray(scale),(4,))[:,None]
        p=np.broadcast_to(np.asarray(power),(4,))[:,None]
        den=sc+(1-sc)*x
        eta=(x/den)**p
        F,L,u=integrand(bits,e,eta,wide,high,lift)
        w=matrix(n,0,1)[0]
        df=p*sc/den*eta/x
        for i in range(4):
            s=tuple(n if i==k else 1 for k in range(4))
            if not plain:F+=L[i]*p[i]*(w[:,1]/w[:,0]-np.log(x)).reshape(s)
        for i in range(4):
            s=tuple(n if i==k else 1 for k in range(4))
            if plus and not bits[1] and e['M'][i]==(0,0,0,1):
                assert all(v[i]==0 for v in e['chi'].values())
                wt=matrix(n,1,1)[1,:,0]*x
            else:wt=w[:,0]
            F*=(wt*df[i]).reshape(s)
        val=float(F.sum(dtype=np.longdouble))
        rows.append(dict(bits=bits,M=e['M'],value=val))
        if report:print(bits,val,round(time.time()-t0,2),flush=True)
    return dict(n=n,scale=scale,power=power,wide=wide,high=high,lift=lift,plain=plain,seconds=time.time()-t0,charts=rows,value=sum(r['value'] for r in rows))
if __name__=='__main__':
    for x in sys.argv[1:]:
        if x=='check':check()
        elif x.isnumeric():
            n=int(x);a=run(n,.72 if '--map' in sys.argv else 1,'--wide' in sys.argv,'--report' in sys.argv)
            print(n,a['value'],a['seconds'],flush=True)
            path=ROOT/f'results/v20ab_fastss_{n}{"m" if a["scale"]!=1 else ""}{"w" if a["wide"] else ""}.json'
            path.write_text(json.dumps(a,indent=2)+'\n',encoding='utf-8')
