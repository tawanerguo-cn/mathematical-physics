"""Near-endpoint long double versus quadruple checks, per cell and per weighted node."""
from v20virt_fgrid import *

def guard(n,m,ex,z=.5):
    rows=[]
    quad=engine(True)
    ext=engine(False)
    rng=np.random.default_rng(601379)
    for part in range(6):
        args,wt=grids(z,part,n,m,ex)
        S,W=angular_data(z,part,*args,'hard')
        tail=S.shape[:-1]
        indices=[tuple(rng.integers([n,n,n,2*m]))for _ in range(32)]
        def low_risk(i,j,k):
            return [(i,j,k,l)for l in (0,m//2,m,2*m-1)]
        for i in (0,1,n//2,n-1):
            for j in (0,1,n//2,n-1):
                for k in (0,1,n-1):
                    indices+=low_risk(i,j,k)
        ix=tuple(np.array(sorted(set(indices))).T)
        s=S[ix]
        b=quad(s)[:,3:];a=ext(s)[:,3:]
        diff=(a-b)*(W[ix]*wt[ix])[:,None]
        assert np.isfinite(b).all()
        top=np.nanmax(abs(diff),axis=-1)
        j=np.nanargmax(top)
        row=dict(part=part,count=len(s),nonfinite=int((~np.isfinite(top)).sum()),
            max_abs_weighted=np.nanmax(abs(diff),axis=0).tolist(),sum_abs_weighted=np.nansum(abs(diff),axis=0).tolist(),
            index=[int(k[j])for k in ix])
        print(row,flush=True)
        rows.append(row)
    data=dict(n=n,m=m,powers=ex,colors=['FFf','FAf','Fff'],checks=rows)
    if z!=.5:data['z']=z
    return data
if __name__=='__main__':
    if '--sides' in sys.argv:
        v=[guard(14,8,(1.5,1.18,2.3),z)for z in (.25,.75)]
        name='v20virt_fguard_sides.json'
    else:
        v=guard(17,10,(1.36,1.11,2.))
        name='v20virt_fguard.json'
    (root/'results'/name).write_text(json.dumps(v,indent=1,allow_nan=False)+'\n',encoding='utf8')
