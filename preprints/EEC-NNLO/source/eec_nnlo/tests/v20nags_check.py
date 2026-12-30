"""Direct two-sphere checks from the exact FAf matrix element."""
import numpy as np, json
from pathlib import Path
import v20na_direct as na
from v20nags_eval import density
def evalpoly(T,args):
    return sum(float(c)*mul([v[int(k)] for k,v in zip(m,args) if k]) for m,c in T.terms())
def mul(args):
    w=1
    for x in args:w=w*x
    return w
def true(gs,br,T,p,q,h,n=18):
    if gs:
        g=p*q;W=p+.5*(1-p)*(1-q)
    else:
        Y=(1-p)/(1-.5*p)
        g=.5*p*Y
        width=[.5*p-g,1-.5*Y,.5*(Y-p)][br]
        W=[g,.5*Y,.5*p][br]+q*width
    k=T*W;s=T*T*g;E=T*(1+g);S=(1-T)*(1-T*g)
    ymax=S/(1-k)
    y=h*ymax;t=k*y
    if gs:
        pre=T*T*(1-g)*y*y*ymax
    else:
        pre=T**5*(2*g)**2/(1-.5*p)*width*y*ymax
    X=E-2*s-t;Y=y-t;D=S*(1-h)
    # In K frame, G/t and Z=H+G are linear forms of lengths 1 and R.
    R=T*(1-g)
    z0=E-2*s/k
    psi=(np.arange(4*n)+.5)*np.pi/(2*n)
    if gs:
        N2=(k-.5*E)**2+s
        x=(s/N2)*(.5*E+np.sqrt(k*(E-k)-s)*np.cos(psi))
        Z=2*x-E
        G=t*(x/k-1)
        pre=pre*x**2
        assert (k*k-.5*k*E+.5*s<0)==bool(br)
    else:
        Z=T*np.sqrt((1+g)**2-8*g)
        G=t*((z0*Z/R**2)+np.sqrt((1-z0**2/R**2)*(1-Z**2/R**2))*np.cos(psi))
    G=G[:,None,None];H=(Z.reshape(-1,1,1)-G)
    z,w=np.polynomial.legendre.leggauss(n)
    z=z[None,:,None]
    phi=psi[None,None,:]
    U=np.sqrt(1-z*z)
    # Choose g as the polar axis in P rest frame.
    Kz=X-2*D*t/Y
    Kx=np.sqrt(X*X-4*D*s-Kz*Kz)
    Nz=H-2*D*G/Y
    Nx=(X*H-Kz*Nz)/Kx
    Ny=np.sqrt(np.maximum(0,H*H+4*D*s-Nx*Nx-Nz*Nz))
    A=(X-Kz*z-Kx*U*np.cos(phi))/2
    B=X-A
    u=Y*(1-z)/2
    v=Y-u
    C=(H-Nz*z-U*(Nx*np.cos(phi)+Ny*np.sin(phi)))/2
    F=H-C
    args=[[1,v,v*v,v*v*v,v**4,v**5,v**6]for v in (D,A,B,s,t,u,v,C,F,G)]
    lines={k:evalpoly(a,args)for k,a in na.LINES.items()}
    total=0
    for den,(a,b) in na.load().items():
        total=total+(evalpoly(a,args)+evalpoly(b,args)/(t*t-G*G))/mul([lines[i]for i in den])
    return np.mean(pre*(total.mean(2)@w)/2)

def run():
    records=[]
    for a in ['s0','s1','s2','g0','g1']:
        gs=a[0]=='g';br=int(a[1])
        T,p,q,h=[.45,.28,.42,.6]
        if gs and br:T,p,q,h=.67,.075,.67,.45
        n=26 if a=='g1' else 22
        ref=true(gs,br,T,p,q,h,16)
        check=true(gs,br,T,p,q,h,n)
        num=density(gs,br,np.array([T]),np.array([[p]]),np.array([[q]]),np.array([h]))[0].item()
        err=abs(num-check)/(1+abs(check))
        print(a,ref,check,num,err,flush=True)
        assert err<1e-8
        records.append(dict(branch=a,point=[T,p,q,h],direct16=ref,n=n,direct=check,reduced=num,normalized_error=err))
    dst=Path(__file__).resolve().parents[1]/'results'/'v20nags_check.json'
    dst.write_text(json.dumps(dict(point_order=['T','p','q','h'],checks=records),indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
