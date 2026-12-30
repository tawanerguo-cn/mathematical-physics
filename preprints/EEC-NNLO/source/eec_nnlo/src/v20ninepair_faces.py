"""Continuum faces of v20virt_pedge with independent blocks in r."""
from v20ninepair_base import *
if __name__=='__main__':single()
from v20virt_grid import angular_data,quadrature,col,idx
import numpy as np

def block(z,part,n,m,ex,sl,symmetric):
    t,w=quadrature(n)
    (x,wx),(y,wy),(r,wr)=[(t**p,p*w*t**(p-1))for p in ex]
    r=r[sl];wr=wr[sl]
    if symmetric:
        wr=wr*(np.pi/2)*np.sin(np.pi*r)
        r=np.sin(np.pi*r/2)**2
    if part in (2,3):
        xi=.5*(1+(1+np.sqrt(1-z))/np.sqrt(z))
        bend=np.arccos(-1/np.sqrt(1+xi*xi))/np.pi
        a,b=quadrature(m)
        phi=np.pi*np.r_[a*bend,bend+(1-bend)*a]
        wp=np.r_[b*bend,b*(1-bend)]
    else:
        phi=np.pi*(np.arange(2*m)+.5)/(2*m)
        wp=np.ones(2*m)/(2*m)
    px=part<5
    py=part<2 or part>=4
    zero=np.zeros(6)
    Ex=Ey=Eo=zero
    g=lambda key,x,y,r,phi: angular_data(z,part,x,y,r,phi,key)
    if px and py:
        l,a=g('corner',r*0,r*0,r,r*0)
        t=a(0,0)
        p=a(1,0);q=a(-1,0);w1=a(0,1)
        r0=(p-q)/2;r1=w1-t;r2=(p+q)/2-t;r3=a(1,1)-p-w1+t
        l=l[:,None]
        u=(l*l/8)*(t/2-l/6*(r0/4+r1/2)+l*l/24*(r2/8+r3/8))
        Eo=wr@u
    if px:
        Y,R,A=np.meshgrid(y,r,phi,indexing='ij')
        M=np.log(y)[:,None,None]
        s,a=g('soft',0*Y,Y,R,A)
        q=s[...,None]/4
        u=a(0);v=a(1);d=a(-1)
        k=q*(u-q*(v-d)/4+q*q*((v+d)/2-u)/3)
        if py:
            U=(l+2*M)/4
            k-=(U*(t+M*r1-U*(r0+M*r3)/2+U*U*r2/3))[:,:,None,:]
        Ex=np.einsum('i,j,k,ijkl->l',wy/y,wr,wp,k,optimize=True)
    if py:
        X,R=np.meshgrid(x,r,indexing='ij')
        L=np.log(x)[:,None,None]
        # Use the smaller of both daughter energies to avoid subtracting
        # two almost equal numbers inside ln(1-frac).
        ev,w=g('colraw',X,0*X,R,0*X)
        i,j=(part,2)if part<2 else (2,3)
        k,h=[a for a in range(4) if a not in (i,j)]
        s=lambda i,j: ev[...,idx(i,j)]
        H=s(k,h);B=s(i,k)+s(j,k);C=s(i,h)+s(j,h)
        z0=np.minimum(s(i,k),s(j,k))/B
        den=s(i,j)
        q=np.log(den*z0*(1-z0))[...,None]/2
        a=lambda t: (w/den)[...,None]*col(H,B,C,z0,np.log(den)+2*t)
        u=a(0);v=a(1)
        k=q*(u-q*(v-u)/2)
        if px:
            U=(l+4*L)/2
            k-=U*(t+L*r0+L**2*r2-U*(r1+L*r3)/2)
        Ey=np.einsum('i,j,ijk->k',wx/x,wr,k,optimize=True)
    return np.stack([Ex,Ey,Eo])

def edges(z,n,m,ex,symmetric=True):
    steps=max(2,min(20,45000//(2*m*n)))
    pieces=[slice(a,min(n,a+steps))for a in range(0,n,steps)]
    out=np.array([sum(block(z,j,n,m,ex,sl,symmetric)for sl in pieces)for j in range(6)])
    if not np.isfinite(out).all():raise ArithmeticError(('nonfinite face',z,n))
    return out.sum(1)

def run(z,save_new=False,orders=(48,64)):
    from v20ninepair_h4 import run as rebuild
    from v20rfseven_guard import usage
    d=read();key=angle(z);h=d['h4'][key]
    top=max([int(a)for a in h['faces']if not h['faces'][a].get('symmetric')])
    trial=h['faces']['24']
    check=edges(z,trial['n'],trial['m'],trial['ex'],False)
    np.testing.assert_allclose(check,trial['values'],atol=2.e-8,rtol=2.e-12)
    prev=np.array(h['faces'][str(top)]['values'])
    ex=(1.8,1.2,1.8)
    for n in orders:
        m=n//2+4
        if str(n)in h['faces']:
            old=h['faces'][str(n)]
            assert old.get('symmetric')and list(ex)==list(old['ex'])and old['m']==m
            a=np.array(old['values'])
        else:
            a=edges(z,n,m,ex)
            h['faces'][str(n)]=dict(n=n,m=m,ex=ex,symmetric=True,values=a.tolist())
        print(z,n,'face change',np.round((a-prev).sum(0),5),'absolute',np.round(abs(a-prev).sum(0),5),usage(),flush=True)
        prev=a
    if save_new:
        n,m=h['best'];t=h['grids'][str(n)+'_'+str(m)]
        save(d);rebuild(z,n,m,t['ex'],t.get('map'))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('z',type=float,nargs='+')
    p.add_argument('--save',action='store_true')
    a=p.parse_args()
    for z in a.z:run(z,a.save)
