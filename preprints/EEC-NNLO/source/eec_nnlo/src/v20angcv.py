"""Angular pole controls and factorized radial weights. No fitted physical inputs."""
from pathlib import Path
import numpy as np
from v20angbulk import sample,grid
import json
root=Path(__file__).resolve().parents[1]
w=np.array([64/27,16/3,12,40/9,10])
def read(name):return json.loads((root/f'results/{name}.json').read_text(encoding='utf-8'))
def target(z):
    p=read('v20angpoints')['points'][z]
    j=w@np.array(read('v19extend')['points'][z]['values'],float)
    a=w@np.array(p['integrated'])
    n=w@np.array(p['pole_nlo'])
    return np.r_[j,n[1]-j[1],a[2]]
def probe(z,seed,n,L,where='pilot',map0=1):
    D=[]
    for j in range(3):
        x=grid(n,seed+787*j)
        val,_=sample(x,j,z,np.exp(L))
        m=1+int(j>0)
        t,u=(2*x[:,4:6]/(5-4*x[:,4:6])).T
        h=m*np.log(t)+np.log(u)+(1+m)*L/2
        M=(m*m+1)*L**2/24
        v=np.einsum('c,nck->nk',w,val[:,:5])
        v0,v1,v2=v.T
        y=v1-h*v0
        k=v2-h*y-(h*h/2-M)*v0
        D.append(np.column_stack([np.full(len(x),j),x,h,v0,y,k,v2,h*v0,h*y+(h*h/2-M)*v0]))
    t=np.vstack(D)
    np.savez_compressed(root/f'results/v20angcv_{where}_{z}_{seed}.npz',table=t,z=z,L=L,seed=seed)
    return t
def stats(t):
    h,v0,y,k,u,r,o=t[:,10:].T
    print('raw means',t[:,10:].sum(0)*3/len(t))
    print('control sd',np.linalg.norm(np.stack([u,o,o+2*y+12*r+15*v0,o+3*y+18*r+30*v0,o+4*y+24*r+55*v0],axis=1),axis=0)*3/len(t))
    print(t[np.argsort(abs(u))[-4:]].round(3))
    print('LS',np.linalg.lstsq(np.stack([y,r,v0],axis=1),o,rcond=None)[0])
    print()
if __name__=='__main__':
    for z,n,seed,s in [('C',8,942,5),('C',8,1363,9),('0.50',6,942,5)]:
        t=probe(z,seed,n,np.log(s));stats(t)
