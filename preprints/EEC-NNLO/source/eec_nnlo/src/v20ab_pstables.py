"""Exact odds-coordinate tables for the seventeen PS angular coefficients."""
from v20ab_pschange import *
import numpy as np
DEST=ROOT/'build/v20ab_pspol'
def pull(f):
    n=int(f.degrees()[1])
    rows=[{} for _ in range(n+1)]
    for v,c in f.terms():
        i,j,k,m=map(int,v)
        rows[j][(i,i,k,m)]=int(c)*2**(n-j)
    a=1+g-r+g*r
    out=0
    for v in reversed(rows):out=out*a+R.from_dict(v)
    return out,2**n
def odds(f):
    v=f;ds=tuple(map(int,f.degrees()))
    for j,x in enumerate((l,t,r,g)):
        axis=3-j
        n=ds[axis]
        rows=[{} for k in range(n+1)]
        for a,c in v.terms():
            rows[int(a[axis])][a[:axis]+(0,)+a[axis+1:]]=c
        # Homogeneous Horner evaluation of (1+x)^n p(x/(1+x)).
        v=0
        d=1
        for data in reversed(rows):
            v=x*v+d*R.from_dict(data)
            d*=1+x
        del rows
    return v,ds
def table(name,keep=False):
    st=time.time()
    src=json.loads((DEST/(name+'.json')).read_text(encoding='utf-8'))
    f=R.from_dict({tuple(a[:4]):a[4] for a in src.pop('p')})
    f,Q=pull(f)
    print('pull',name,len(f),f.degrees(),round(time.time()-st,2),flush=True)
    p,ds=odds(f)
    print('odds',name,len(p),ds,round(time.time()-st,2),flush=True)
    buf=np.empty((len(p),5),np.float64)
    if keep:terms=[]
    for i,(a,c) in enumerate(p.terms()):
        buf[i]=(*a,float(c))
        if keep:terms.append([*map(int,a),int(c)])
    src['Q']*=Q;src['odds']=ds
    if keep:src['terms']=terms
    np.savez_compressed(DEST/(name+'_table.npz'),data=buf)
    (DEST/(name+'_meta.json')).write_text(json.dumps(src,separators=(',',':'))+'\n',encoding='utf-8')
    return p
if __name__=='__main__':
    names=[x.stem for x in DEST.glob('*.json') if '_' not in x.stem] if '--all' in sys.argv else sys.argv[1:]
    for name in names:
        if not (DEST/(name+'_meta.json')).exists():table(name)
