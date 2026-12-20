"""All-angle qg chart. No four-angle sampling: the azimuthal rule is exact."""
from v20sing_mixfast import *
from math import prod
import time,json

def rule(n,kind):
    if kind=='legendre':
        x,w=np.polynomial.legendre.leggauss(n)
    else:
        k=np.arange(n)
        th=(k+.5)*(np.pi/n)
        x=-np.cos(th)
        # Fejer I, integrated Chebyshev moments
        h=np.arange(1,n//2+1)
        w=2/n*(1-2*(np.cos(np.outer(th,2*h))/(4*h**2-1)).sum(1))
    return (x+1)/2,w/2
def smooth(s,n=2):
    if n==1:return s,np.ones_like(s)
    if n==2:return s**2*(3-2*s),6*s*(1-s)
    if n==3:return s**3*(10-15*s+6*s**2),30*s**2*(1-s)**2
    if n==7:return s**2*(3-2*s)+.02*s*(1-s)**2,6*s*(1-s)+.02*(1-s)*(1-3*s)
    if n==4:return s**2,2*s
    if n==5:return 1-(1-s)**2*(1+s),1+2*s-3*s*s
    if n==6:return s*s*(2-s),s*(4-3*s)
    raise ValueError(n)
def coords(n,kind):
    a,b,c=(n,n,n) if isinstance(n,int)else n
    x,wx=rule(a,kind)
    y,wy=rule(b,kind)
    u,wu=rule(c,kind)
    x,y,u=[g.ravel()for g in np.meshgrid(x,y,u,indexing='ij')]
    w=prod(np.meshgrid(wx,wy,wu,indexing='ij')).ravel()
    return x,y,u,w

def intervals(z):
    h=z/(1-z)
    for p,q in zip([0,h] if h<1 else [0],[h,1] if h<1 else [1]):
        yield False,p,q
    # Parameter x=(r-1)/(r+1), split r=h at x=2z-1
    for p,q in zip([0,2*z-1]if z>.5 else [0],[2*z-1,1]if z>.5 else [1]):
        yield True,p,q
def chart(z,x,y0,u0,w0,tail=4,low=7,xy=2,top=1):
    y,dy=smooth(y0,xy);u,du=smooth(u0,xy)
    for upper,a,b in intervals(z):
        v,dv=smooth(x,tail if upper and b==1 else (low if a==0 and not upper else 2))
        v=a+(b-a)*v
        w=w0*dv*dy*du*(b-a)
        if not upper:
            r=v;B=r*y;A=B*u
            yield 'low',(A,B,r,B*(1-u),r*(1-y),-(1-r)-r*(1-y)-B*(1-u),-(1-r)-r*(1-y)),w*B*r
            continue
        r=(1+v)/(1-v);w=w*2/(1-v)**2
        for s,d,J in ((y,y*y*u,y*y),(y*u,y*y,2*y*y)):
            B=1-s
            A=B*(1-d)
            yield 'pair',(A,B,r,B*d,r-1+s,-s-B*d,-s),w*B*J
        for s,h,W in ((y,y*u,y),(y*u,y,y)):
            A=1-s
            B=1+(r-1)*h
            yield 'cross',(A,B,r,(r-1)*h+s,(r-1)*(1-h),-s,(r-1)*h),w*(r-1)*W
        for d,s,W in ((y,y*u,y),(y*u,y,y)):
            if top:
                k=1-1/r
                B=1/(1-k*d)
                T=1+(B-1)*s
                A=B/T
                b0=k*d*B
                yield 'high',(A,B,r,A*b0*s,r*k*(1-d)*B,b0*(1-s)/T,b0),w*W*k*B**3*b0/T**2
            else:
                B=1+(r-1)*d
                A=B-(B-1)*s
                b0=(r-1)*d
                yield 'high',(A,B,r,b0*s,(r-1)*(1-d),b0*(1-s),b0),w*W*(r-1)*b0

def precise(tag,point):
    A,B,r,d,m,a0,b0=point
    return (r>120)&(A<2.e-4)&(tag=='cross')
def rescue(tag,point,z,q,W):
    from v20sing_mixprec import one
    sel=precise(tag,point)
    if not sel.any():return 0,0.,0.
    old=q[sel,1]
    new=np.array([one(x,z)for x in np.array(point).T[sel]])
    q[sel,1]=new
    return int(sel.sum()),float(W[sel]@(new-old)),float(abs(W[sel]*(new-old)).sum())
def evaluate(z,n,kind='legendre',tail=4,low=7,xy=2,top=1,precision='mixed',report=False):
    st=time.perf_counter()
    pts=coords(n,kind)
    vals={};peaks={};recheck=0;difference=0.;extra=0;change=0.;corr=0.
    for tag,point,W in chart(z,*pts,tail=tail,low=low,xy=xy,top=top):
        if precision=='mixed':
            q=stable(point,z,'double')
            A,B,r,d,m,a0,b0=point
            scale=z/(1-z)
            # Collinear gluon pair or simultaneous Gram degeneration.
            risk=((r<.006*np.sqrt(scale))|((r>16)&(A<.003))|
                  ((r>130)&(A<.025))|~np.isfinite(q[:,1]))
            if risk.any():
                recheck+=int(risk.sum())
                val=stable([x[risk]for x in point],z,'long')
                difference+=float(np.sum(abs(W[risk]*(val[:,1]-q[risk,1]))))
                q[risk]=val
            count,net,diff=rescue(tag,point,z,q,W)
            extra+=count
            change+=net
            corr+=diff
        else:q=stable(point,z,precision)
        f=W*q[:,1]
        if not np.isfinite(f).all():raise ArithmeticError('nonfinite angular rule')
        peaks[tag]=max(float(max(abs(f))),peaks.get(tag,0))
        vals[tag]=vals.get(tag,0)+float(f.sum())
    info=dict(z=z,n=n,kind=kind,tail=tail,low=low,xy=xy,top=top,precision=precision,
              rechecked=recheck,precision_change=difference,acb_points=extra,acb_change=change,acb_abs=corr,parts=vals,sum=sum(vals.values()),seconds=time.perf_counter()-st,peak=peaks)
    if report:print(z,n,kind,recheck,round(difference,13),' '.join('%.12g'%x for x in vals.values()),'sum %.14g'%info['sum'],'s',round(info['seconds'],2),flush=True)
    return info
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):evaluate(.5,n,report=True)
