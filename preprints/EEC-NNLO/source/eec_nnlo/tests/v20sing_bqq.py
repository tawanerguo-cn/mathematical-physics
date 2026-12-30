"""Independent spinor and differential checks of the Bqq all-angle function."""
from v20sing_banchor import *
from v20sing_bphi import read
import v20sing
from mpmath import mp
import singlet_box as spin
import numpy as np

def phi_kernel(t,X,q,u,table):
    t,X,q,u=map(lambda r:mp.mpf(str(r)),(t,X,q,u))
    Y=1+q-X;v=t*t*q;e=(1-t)*(1-q*t)
    h=t*u;j=t*(1+q-u)
    W=q*(1-t*Y)/(X-t*q); V=q*(1-t*X)/(Y-t*q)
    signs=[1, -2*int(u<W),-2*int(1+q-u<W),-2*int(u<V),-2*int(1+q-u<V)]
    powers=[[a**i for i in range(38)]for a in (u,X,q,t)]
    def poly(F):
        return mp.fsum(mp.mpf(str(c))*prod(w[int(i)]for w,i in zip(powers,k))for k,c in F.terms())
    def val(r):return poly(r.num)/poly(r.den)
    f={'one':1,'lnr':mp.log(h),'lnu':mp.log(j),'lnv':mp.log(v),'lne':mp.log(e),
       'I':spin.triangle(v,e,1),'E':spin.easy(h,j,v,1)}
    for k,y in [('r',h),('u',j)]:
        f['B'+k]=spin.hard(e,y,v,1,f['I'])
        for b,s in [('v',v),('w',1)]:
            f['L0'+k+b]=spin.L0(y/s)
            f['L1'+k+b]=spin.L1(y/s)
    return mp.fsum(f[k]*mp.fsum(sign*val(r)for sign,r in zip(signs,row)if sign)for k,row in table.items())
def momenta(t,X,q,u,n):
    Y=1+q-X;z=q/(X*Y)
    x=t*X;y=t*Y;m=np.sqrt((1-t)*(1-t*q))
    A=np.array([0,0,x])/2
    B=y*np.array([2*np.sqrt(z*(1-z)),0,1-2*z])/2
    K=-A-B;h=1-(x+y)/2
    axis=-K/np.linalg.norm(K)
    eta=(1+q-2*u)/(1-q)
    phi=(np.arange(n)+.347)*2*np.pi/n
    r=np.sqrt(1-eta*eta)
    N=(eta*axis+r*np.cos(phi)[:,None]*np.array([axis[2],0,-axis[0]])+r*np.sin(phi)[:,None]*np.array([0,1,0]))
    def pair(Q):
        p=Q@K
        return np.column_stack([h+p,m*Q+K*(1+p/(h+m))[:,None]])/2
    return np.stack([np.tile(np.r_[x/2,A],(n,1)),np.tile(np.r_[y/2,B],(n,1)),pair(N),pair(-N)],axis=1)
def phi_check():
    tab=read();rows=[]
    mp.dps=50
    for t,x,q,u in [(.64,.61,.18,.195),(.64,.61,.18,.375),(.64,.61,.18,.72),(.64,.61,.18,.975),(.3,.32,.06,.12)]:
        F=phi_kernel(t,x,q,u,tab)
        p=momenta(t,x,q,u,240)
        S=v20sing.cut4(p,False)[:,0].mean()
        err=abs(S-float(F))/(1+abs(S))
        print(t,x,q,u,float(F),S,err,flush=True)
        rows.append(dict(point=[t,x,q,u],exact=mp.nstr(F,24),spin=S,error=err))
    return rows
def sphere(t,x,q):
    def one(idx,X):
        col={(b,tuple(w)):value(flip(unpack(n,d)),t,X,q)for b,w,n,d in load('bu'+str(idx))}
        G=anchor(idx,col,X,q,t)
        return sum(G[k]*v for k,v in col.items())
    return (one(0,x)-4*(one(1,x)+one(1,1+q-x)))/(1-q)
def direct(t,x,q,n):
    X=x
    Y=1+q-X
    z=q/(X*Y)
    x=t*X;y=t*Y
    m=(1-t)*(1-t*q)
    H=1-m;D=np.sqrt(1-z*H)
    w=x*D/(H-x*(1-D))
    j0=2*np.sqrt(m)*H/((D*(1-w)+w)*(D*w+1-w))
    r,W=np.polynomial.legendre.leggauss(n)
    r=(r+1)/2
    W=W/2
    sec=np.repeat(np.arange(8),n*n)
    a=np.tile(np.repeat(r,n),8);b=np.tile(r,n*8)
    wt=np.tile(np.repeat(W,n),8)*np.tile(W,n*8)/8
    v=np.column_stack([np.full_like(a,np.sqrt(m)),np.full_like(a,w),(sec+a)/8,b])
    p,j=v20sing.four(v,z)
    A=v20sing.cut4(p,False)[:,0]
    mu=j*wt/(j0*(x*y)**2/2)
    return np.sum(A*mu),np.sum(mu)
def sphere_check():
    ctx.cap=84;ctx.dps=82
    rows=[]
    for a,b,c in [(64,61,18),(33,41,7),(78,53,31)]:
        t,x,q=Q(a,100),Q(b,100),Q(c,100)
        h=sphere(t,x,q)
        S,m=direct(float(t),float(x),float(q),16)
        diff=abs(float(h.real)-S)/(1+abs(S))
        rows.append(dict(point=list(map(str,(t,x,q))),gpl=h.real.str(28),spin=S,scaled_error=diff,normalization=m))
        print(rows[-1],flush=True)
    return rows
if __name__=='__main__':
    ph=phi_check()
    sp=sphere_check()
    con=[]
    for idx in (0,1):
        h,err=kcheck(idx,Q(2,5),Q(1,2),76,92)
        con.append(dict(idx=idx,k='2/5',z='1/2',value=h.real.str(28),maxerr=err[0]))
    row=dict(phi=ph,sphere=sp,connection=con)
    (root/'results/v20sing_Bqq_checks.json').write_text(json.dumps(row,indent=1)+'\n',encoding='utf-8')
    assert max(e['error']for e in ph)<1e-10
    assert max(e['scaled_error']for e in sp)<1e-9
    assert max(e['maxerr']for e in con)<1e-14

