"""Check the joint r/phi primitive against the older rational ray and a separate Wick evaluator."""
from v20sing_rrprimitive import *
import v20sing_radial as radial
import numpy as np
from v20srr import batch
CHANNELS=('same','cross','qg')
def numeric(params,n=96,m=256):
    z,bx,kx,ky,L,q=[float(a) for a in params]
    P=bx*bx*(1-z)/z
    K=np.array(sphere(kx,ky))
    B=np.array(sphere(bx,0.))
    h=np.cross(K,[0.,1.,0.]);h=h/np.linalg.norm(h)
    g=np.cross(K,h)
    phi=(np.arange(m)+.38196601125)*2*np.pi/m
    C=(1-q*q)/(1+q*q)*K+2*q/(1+q*q)*(np.cos(phi[:,None])*h+np.sin(phi[:,None])*g)
    p=np.tile(np.r_[z,P,L,B,K,K],(m,1))
    p[:,6:9]=C
    return batch(z,p,n=n,direct=True,slow=True)[:,:3].mean(0)
def ray(params,data,v):
    z,bx,kx,ky,L,q=params
    X,Y,Z=[p(v,0)/(1+v*v)for p in data['C']]
    return radial.shape(z,bx,X/(1+Z),Y/(1+Z),kx,ky,L)
def fix(F,v):
    ans=P0
    for p in coeffs(F)[::-1]:ans=ans*v+p
    return ans
def check(params):
    print('case',params,flush=True)
    ctx.dps=120
    data=shape(*params)
    out=dict(inputs=list(map(str,params)),channels={})
    prec=numeric(params,100,512)
    high=numeric(params,136,1024)
    low=numeric(params,64,256)
    direct=[low.tolist(),prec.tolist(),high.tolist()];out['direct']=direct
    print('direct',direct,flush=True)
    for i,ch in enumerate(CHANNELS):
        N,D=combined(data,ch)
        rays=[Q(0),Q(1,3),Q(-2)]
        for q in rays:
            n,d=radial.radial(ray(params,data,q),ch)
            assert fix(N,q)*(1+q*q)*d==n*fix(D,q)
        vals,info=decompose(N,D)
        F=Primitive(vals)
        row=dict(n=list(map(int,N.degrees())),d=list(map(int,D.degrees())),terms=info,
                 ray_checks=len(rays),cuts=len(F.cuts),degrees=[])
        last=None
        for num,ratio in ((40,.47),(68,.43),(100,.39)):
            ans=F.value(num,ratio)
            assert abs(ans.imag)<arb('1e-40') and F.bad<1.e-40
            point=dict(order=num,ratio=ratio,disks=F.steps,negative_powers=F.bad,real=ans.real.str(52))
            if last is not None:point['change']=float(abs(ans-last))
            row['degrees'].append(point)
            last=ans
        row['independent_diff']=abs(high[i]-float(ans.real))
        assert row['independent_diff']<2.e-10
        assert row['degrees'][-1]['change']<1.e-20
        out['channels'][ch]=row
        print(ch,ans.real.str(28),row['independent_diff'],row['degrees'][-1]['change'],flush=True)
    return out
if __name__=='__main__':
    out=dict(order=['z','bx','kx','ky','L','tau'],channels=CHANNELS,
             scope='Full radial and cone-azimuth primitive at fixed recoil. Finite Taylor ball radii exclude the truncation error.',
             direct_orders=[[64,256],[100,512],[136,1024]],cases=[])
    for p in [(*example()[:-1],Q(1,3)),
              tuple(map(Q,['37/100','2/5','1/3','-3/5','3/4','5/3'])),
              tuple(map(Q,['3/4','3/4','2/5','1/4','4/5','1/5']))]:
        out['cases'].append(check(p))
        (ROOT/'results/v20sing_rrprimitive.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
