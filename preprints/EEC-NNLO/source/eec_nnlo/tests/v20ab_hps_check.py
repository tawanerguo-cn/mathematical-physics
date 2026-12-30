"""Independent check of all PS charts through the MCFM tensor ring."""
import numpy as np
from v20ab_hps import chart,load_data,ROOT,json
from primary_fixed import ring,pol4

def run(z):
    data,fan=load_data(z)
    axis=np.array([[.491],[.654],[.736]])
    pts=[]
    for c in fan:
        for j in range(len(c['charts'])):
            h,(w,v,t)=chart(z,c,j,axis,data,quad=True,point=True)
            pts.append(dict(corner=c['corner'],j=j,poly=h,w=w,v=v,t=t))
    w,v,t=np.array([[p['w'],p['v'],p['t']] for p in pts]).T
    g=w*v
    A=w+z*(1-w)*(1-v)
    D=1-t*A
    R=1-t*g
    S=(1-t)*R
    u=g*t*t
    E=t*(1+g)/2;k=t*(1-g)/2
    r=(1-t)*(A-g)/(D*(1-g))
    c=1-2*r
    X=(1-t)*R/D
    l=np.zeros_like(X)
    a=np.stack([1-E-k*c,np.sqrt(S*(1-c*c)),l,(1-E)*c-k],axis=1)/2
    b=np.stack([1-E+k*c,-np.sqrt(S*(1-c*c)),l,-(1-E)*c-k],axis=1)/2
    K=np.stack([E,l,l,k],axis=1)
    p=K/2
    p[:,1]=np.sqrt(u)/2
    p4=np.stack([a,b,p,K-p],axis=1)
    N=t*X*((1-z)*w+z*v)
    values=ring(p4[:,:1],K,u,pol4(p4,u,True),z)*u*N/(16*X*X)
    for row,v in zip(pts,values):
        row['MCFM']=float(v)
        row['diff']=float(v)-row['poly']
    print('max',max(abs(p['diff']) for p in pts),flush=True)
    (ROOT/f'results/v20ab_hps_check_{z}.json').write_text(json.dumps(pts,indent=2)+'\n',encoding='utf-8')
    return pts
if __name__=='__main__':
    for z in [.5,.95,.01]:
        a=run(z)
        assert max(abs(p['diff']) for p in a)<1.e-8
