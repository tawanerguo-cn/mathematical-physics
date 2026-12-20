from v15wall import *
from v14wall import analytic as hi3
from v14wall_sector import scaled
from math import ceil,sqrt
def compare(z,ref):
    n=max(28,ceil(16/sqrt(1-z)))
    m=max(36,ceil(20/sqrt(1-z)))
    a=analytic(z,n);b=analytic(z,m)
    e=scaled(b[:,:3],hi3(z))
    comp=np.max(abs(b-ref)/(1+abs(ref)),axis=0)
    print(z,n,m,e,scaled(a,b),comp,flush=True)
    return dict(orders=[n,m],low=a.tolist(),high=b.tolist(),scaled_change=scaled(a,b),
        v14hi=e,v14sector=comp.tolist())
def create():
    ref=json.loads((root/'results/v14wall.json').read_text())['points']
    rows={z:compare(float(z),np.array(v['ordered50'])) for z,v in ref.items()}
    out=dict(scope='independent-sphere J_D/u^2 only. Analytic whole Dalitz series. No physical RR sum',
        variable='u=-epsilon',colors=cols,powers=list(range(-4,1)),points=rows)
    (root/'results/v15wall.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':create()
