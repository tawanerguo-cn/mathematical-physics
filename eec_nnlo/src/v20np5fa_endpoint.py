"""Three-body formula for all one-soft contact terms and the right triple-cap logarithm."""
import numpy as np
from mpmath import mp
from v20np5fa_kernels import save
from v20np5fa_global import order
from v20np5fa_single import Ray,polyfit,moments
from v20np5fa_compact import collect,TABLE

def hard(z,k):
    m,n=[i for i in range(3)if i!=k]
    p=[1]*3;q=[1]*3;e=[0]*3
    e[k]=1;p[n]=q[m]=0
    R=Ray(z,m,n,p,q,e)
    y=R.knots()
    coeff=polyfit(R,y)
    def I(kind='unit',a=1):
        return mp.fdot(coeff,moments(y,len(coeff)-1,kind,a))/(8*z**2*(1-z)*R.H**3)
    V=I()
    a=V*mp.log(R.A-1)
    lm=a+I('log')-I('log1p',1)
    ln=a-I('log1p',R.A)
    lg=mp.zero if k==1 else lm if m==1 else ln
    return V,lm+ln-lg,lg

def weights(key):
    gx=mp.zeta(2)*mp.log(2)-3*mp.zeta(3)/4
    gy=mp.zeta(3)/4-mp.zeta(2)*(1-mp.log(2))+mp.zeta(2)**2/12
    n,d,D,N,H,b,h,a0,b0,e0=TABLE[key]
    return (b0+h)*gx-(3+a0)*gy/2-e0*mp.zeta(3)

def closed(z):
    z=mp.mpf(str(z))
    obs=tuple(hard(z,k)for k in range(3))
    V,A,G=[sum(i)for i in zip(*obs)]
    qg=obs[1][0]*8/3+(obs[0][0]+obs[2][0])*(mp.mpf(4)/3+3*mp.pi/8-mp.mpf(1)/4)
    gq=-3*V+2*A-qg
    gg=-11*V/3+4*G
    values={'qq':mp.zero,'qg':qg,'gq':gq,'gg':gg}
    full=qg+gq+gg
    assert abs(full-(-20*V/3+2*(A+2*G)))<mp.sqrt(mp.eps)
    return dict(**values,total=full,log_cap=8*mp.zeta(3)*full,
                single_constant=sum(v*weights(k)for k,v in values.items()))
def direct(z,n):
    grid=order(z,n,edge=True)
    q={k:0. for k in TABLE}
    for row,v in zip(collect(),grid):q[row['kind']]+=float(v)
    return dict(**q,total=sum(q.values()),log_cap=8*float(mp.zeta(3))*sum(q.values()),
                single_constant=sum(v*float(weights(k))for k,v in q.items()))
def run():
    rows={}
    with mp.workdps(78):
        for z in (.25,.5,.75,.9,.99):
            out=closed(z)
            levels={str(n):direct(z,n) for n in (24,48,96,154)}
            err={k:max(abs(v[j]-float(out[j]))/(1+abs(float(out[j])))for j in v) for k,v in levels.items()}
            print(z,'closed',np.array(list(out.values()),float),'errors',err,flush=True)
            rows[str(z)]=dict(closed={k:mp.nstr(v,38)for k,v in out.items()},direct=levels,max_relative=err)
    save('endpoint',dict(scope='Integrated hard endpoints of the single-soft difference. The triple-cap logarithm is part of the finite angular transfer already.',points=rows))
if __name__=='__main__':run()
