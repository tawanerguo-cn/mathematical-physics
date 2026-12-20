"""Direct all-pair C parameter on unit-normalized four-event phase space."""
from pathlib import Path
from itertools import combinations
from math import prod,fsum
from functools import lru_cache
import ctypes as ct,os,json,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
PAIRS=list(combinations(range(4),2));CROSS=((0,2),(0,3),(1,2),(1,3))
def guard():
    from v20rfseven_guard import install
    install(915)
    if os.name=='nt':assert ct.windll.kernel32.SetPriorityClass(ct.c_void_p(-1),0x40)
def legs(u,orient=0,fold=True):
    """u columns threshold, mass split, two polar variables, relative azimuth."""
    g,t,v,l,h=u.T
    if fold:t=t/2
    r=1-g*g
    a=r*t;b=r*(1-t)
    p=g*np.sqrt((1+r)*(1+a-b)*(1-a+b))/2
    E=(1+(a-b)*r)/2;F=1-E
    jac=16*a*b*r*g*p
    if orient==0:
        c=v;d=l;phi=np.pi*h
    elif orient==1:
        c=np.cos(np.pi*v/2);d=np.cos(np.pi*l/2);phi=np.pi*h
        jac*=np.sin(np.pi*v/2)*np.sin(np.pi*l/2)*(np.pi/2)**2
    else:
        c=np.cos(np.pi*v/2);d=np.cos(np.pi*l/2);phi=np.pi*(.5-.5*np.cos(np.pi*h))
        jac*=np.sin(np.pi*v/2)*np.sin(np.pi*l/2)*np.sin(np.pi*h)*(np.pi/2)**3
    x=a*np.sqrt((1-c)*(1+c));y=b*np.sqrt((1-d)*(1+d))
    z=x*0;j=y*np.cos(phi);k=y*np.sin(phi)
    data=[[E+p*c,x,z,p+E*c],[E-p*c,-x,z,p-E*c],[F+p*d,j,k,-p-F*d],[F-p*d,-j,-k,-p+F*d]]
    return np.ascontiguousarray(np.array(data).transpose(2,0,1)*.5),jac
def basic(p):
    n=p[:,:,1:]/p[:,:,:1]
    x=p[:,:,0]*2
    z=np.sum((n[:,None]-n[:,:,None])**2,axis=-1)/4
    s=x[:,None,:]*x[:,:,None]*z
    b=np.sum((n[:,None]+n[:,:,None])**2,axis=-1)/4
    return x,z,s,b,3*s*b
def insert(p):
    from scipy.special import spence
    from singlet_born import Gs
    x,z,s,b,c=basic(p)
    G=Gs(*(s[:,i,j]for i,j in PAIRS))/32
    det=0;ds=0;glob=0
    for (i,j),sg in zip(CROSS,[1,-1,-1,1]):
        h=z[:,i,j];a=np.log(s[:,i,j])
        det+=sg*a;ds+=sg*a*a
        glob+=sg*(np.log(h)**2+2*spence(h))
    total=sum(c[:,i,j]for i,j in PAIRS)
    local=0;parts=[]
    for i,j in PAIRS:
        k,l=sorted({0,1,2,3}-{i,j})
        P=s[:,k,l]
        E=s[:,:,k]+s[:,:,l]
        phi=0
        for (m,n),sg in zip(CROSS,[1,-1,-1,1]):
            h=P*s[:,m,n]/(E[:,m]*E[:,n])
            phi+=sg*(np.log(h)**2+2*spence(h))
        v=G*(ds-2*det*np.log(P)-phi)
        parts.append(v)
        local+=v*c[:,i,j]
    return total,local,total*G*(ds+22*det/3-glob),np.array(parts).T
def four(p,wt,precision='mixed'):
    from v20sing import cut4
    total,gp,gq,sp=insert(p)
    a=cut4(p,precision!='long')
    if precision=='mixed':
        x,z,s,b,c=basic(p)
        bad=np.logical_or.reduce([np.minimum(s[:,i,j],x[:,i]*x[:,j]*b[:,i,j])<1.e-7 for i,j in PAIRS])
        bad|=(np.max(abs(a[:,[0,2,3]]*wt[:,None]),axis=1)>20)|(~np.isfinite(a).all(axis=1))
        if np.any(bad):a[bad]=cut4(p[bad],False)
    f=total*a[:,3]/2
    box=total*(a[:,0]+a[:,2])/2
    return np.column_stack([box,f,gp,gq,np.ones(len(p)),total])*wt[:,None]
@lru_cache(None)
def leg(n,kind='GL'):
    if kind=='GL':
        x,w=np.polynomial.legendre.leggauss(n)
        return (1+x)/2,w/2
    if kind=='FI':
        t=(np.arange(n)+.5)*np.pi/n
        h=1-sum(2*np.cos(2*k*t)/(4*k*k-1)for k in range(1,n//2+1))
        return (1-np.cos(t))/2,h/n
    raise ValueError(kind)
def grid(orders,kind='GL',step=4096):
    ne=prod(orders)
    for i in range(0,ne,step):
        k=np.unravel_index(np.arange(i,min(i+step,ne)),orders)
        v=np.column_stack([leg(n,kind)[0][j]for n,j in zip(orders,k)])
        w=np.prod([leg(n,kind)[1][j]for n,j in zip(orders,k)],axis=0)
        yield v,w
def h4(n,orient=1,kind='GL',precision='mixed'):
    t0=time.time();peak=0.;rows=[]
    if isinstance(n,int):n=(n,n,n,n,n)
    for u,w in grid(n,kind):
        p,j=legs(u,orient)
        val=four(p,j,precision)
        if not np.isfinite(val).all():raise ArithmeticError('nonfinite H4')
        peak=max(peak,float(np.max(abs(val))))
        rows.append(w@val)
    b,f,g,h,m,c=map(float,np.sum(rows,axis=0))
    return dict(orders=n,orient=orient,kind=kind,precision=precision,B=b,F=f,GP=g,GQ=h,
             H4=b+f+g,H4global=b+f+h,phase=m,unitC=c,peak=peak,seconds=time.time()-t0)
def save(name,obj):
    (RES/('v20cms'+name+'.json')).write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
def main():
    rows=[]
    for n in (4,6,8,10):
        for h in [0,1,2]:
            row=h4(n,h);print(row,flush=True);rows.append(row)
            save('_h4pilot',rows)
if __name__=='__main__':
    guard()
    main()
