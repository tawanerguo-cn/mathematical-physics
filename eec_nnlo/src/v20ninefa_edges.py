"""Independent evaluation of the additive H4 boundary integrals at the six side angles."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20ninefa import path,load,work,sides,np,json,na
from v20virt_pedge import edgesum
import time


def check(z):
    start=time.monotonic()
    grids=[]
    for n,m,ex in ((24,16,(1.6,1.2,3.)),(36,22,(1.7,1.2,3.4))):
        A=edgesum(z,n,m,ex,True)[:,3:]
        assert np.isfinite(A).all()
        grids.append(dict(n=n,m=m,ex=ex,edges=A.tolist()))
    ref=float(na.read('v20hardff_raw')['points'][str(z)]['H4'])
    records=[]
    for i in (0,1):
        a=load(z,i,'virt')
        E=edgesum(z,a['n'],a['m'],a['ex'])[:,3:]
        delta=A-E
        v=a['H4']+delta.sum(0)
        records.append(dict(n=a['n'],change=delta.sum(0).tolist(),sum_change=abs(delta).sum(0).tolist(),
                            updated_H4=v.tolist(),Fff_minus_independent=v[2]-ref))
    t=dict(z=z,grids=grids,runs=records,face_variation=abs(A-np.array(grids[0]['edges'])).sum(0).tolist())
    path(z,1,'edges').write_text(json.dumps(t,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(z,records[-1],round(time.monotonic()-start,1),usage(),flush=True)


if __name__=='__main__':
    for z in sides:check(z)
