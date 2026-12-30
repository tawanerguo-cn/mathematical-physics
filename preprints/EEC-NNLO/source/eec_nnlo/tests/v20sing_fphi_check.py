"""Independent MCFM spinors on all six ordered measurement orbits."""
from v20sing_fphi import *
from v20sing_bqq import momenta
import singlet_rv as rv
import numpy as np

def reference(p):
    a,b,s=rv.angles(p)
    def make(idx,flip=False):
        ind=np.ix_([0]+list(idx),[0]+list(idx))
        return (b[ind],a[ind],s[ind])if flip else (a[ind],b[ind],s[ind])
    v=0
    for st in ('pp','pm'):
        flip=st=='pp'
        _,f=rv.primitive(make(range(6)),st)
        h,_=rv.primitive(make((2,3,0,1,5,4)if flip else (2,3,0,1,4,5),flip),st,False)
        v+=(f*h.conj()).real.reshape(-1,6).sum(1)
    return v
def regulator_weight(m,L):
    if not L:return 1
    E=2*m[:,:,0]
    out=np.ones(len(m))
    for i in range(4):
        out*=(1-E[:,i]**L)**2
        for j in range(i):
            h=2*(m[:,i,0]*m[:,j,0]-np.sum(m[:,i,1:]*m[:,j,1:],axis=1))
            out*=((1-(1-h)**L)*(1-(1-E[:,i]*E[:,j]+h)**L))**2
    return out
def spin(pair,z,t,q,Y,n=768,regulator=0):
    z,t,q,Y=map(float,(z,t,q,Y))
    if pair in ('12','34'):
        x=(1-Y)/(1-z*Y);y=Y
        w=q;q=z*x*y;u=q+(1-q)*w
        k=momenta(t,x,q,u,n)
        if pair=='34':k=k[:,[2,3,0,1]]
        return (x*y*t*t)**2*(reference(k)*regulator_weight(k,regulator)).mean()
    y=Y
    v=t*t*q;e=(1-t)*(1-t*q)
    h=(1+v-e)/2;L=t*(1-q)/2
    cy=(h-1+e/y)/L;sy=np.sqrt(1-cy*cy)
    c=1-2*z;s=2*np.sqrt(z*(1-z))
    p=(np.arange(n)+.316)*2*np.pi/n
    N=np.stack([s*np.cos(p),s*np.sin(p),c+0*p],axis=1)
    K=L*np.array([sy,0,cy])
    x=v/(h-N@K)
    p1=np.column_stack([x/2,x[:,None]*N/2])
    p2=np.r_[h,K]-p1
    p3=np.zeros_like(p1);p3[:,0]=p3[:,3]=y/2
    p4=np.array([1,0,0,0])-p1-p2-p3
    a,b=pair
    i=({'1','2'}-{a}).pop();j=({'3','4'}-{b}).pop()
    u=dict(zip((a,i,b,j),(p1,p2,p3,p4)))
    m=np.stack([u[h0]for h0 in '1234'],axis=1)
    return np.mean(x**3*y/v*reference(m)*regulator_weight(m,regulator))

if __name__=='__main__':
    records=[]
    for z,t,q,Y in [('1/2','16/25','9/50','3/5'),('37/100','4/5','1/10','7/17')]:
        for pair in s4v3.pairs:
            args=list(map(rat,(z,t,q,'2/5'if pair in ('12','34')else Y)))
            val,n,order=project(pair,*args,detail=True)
            old=spin(pair,*args)
            err=abs(float(val)-old)/(1+abs(old))
            print(pair,val.str(16),old,err,flush=True)
            records.append(dict(pair=pair,z=z,t=t,q=q,Y=str(args[-1]),value=val.str(35),n=n,order=order,reference=old,scaled_error=err))
    for pair in ('12','13','14','23','24','34'):
        args=list(map(rat,('1/2','16/25','9/50','2/5'if pair in ('12','34')else '3/5')))
        val,n,order=project(pair,*args,dps=150,detail=True,regulator=1)
        old=spin(pair,*args,regulator=1)
        err=abs((float(val)-old)/old)
        print('W1',pair,val.str(16),old,err,flush=True)
        records.append(dict(pair=pair,z='1/2',t='16/25',q='9/50',Y=str(args[-1]),regulator=1,value=val.str(35),n=n,order=order,reference=old,relative_error=err,scaled_error=err))
    (ROOT/'results/v20sing_fphi.json').write_text(json.dumps(records,indent=1)+chr(10),encoding='utf-8')
    assert max(r['scaled_error']for r in records)<1e-8
