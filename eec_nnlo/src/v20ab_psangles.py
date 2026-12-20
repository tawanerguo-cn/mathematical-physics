"""All-angle finite PS moments on the 134 projected cones."""
import json,sys,time,math
from pathlib import Path
import numpy as np
from v20ab_pssum import atlas,chart,ROOT
from v20ab_psregular import regular
from v20ab_odds import tables
from v20ab_allps import label

def ratios(z,m):
    a=(1-z)/z
    if tuple(m)==(1,0,0,0):return a
    if tuple(m)==(0,1,0,0):return 1/a
    return 1.
def setup(z,j,e,quality):
    radial=j<40
    base=(17 if radial else 13)+quality
    sc=[];nn=[]
    for m,orders in zip(e['M'],e['orders']):
        size=sum(m)
        ratio=ratios(z,m) if radial else 1.
        n=base
        v=1.17+.11*(size-1)
        if radial:
            if min(orders.values())<0:n+=3
            if size==1 and m[0]+m[1]:
                v=min(14.,max(.8,1.66*math.sqrt(ratio)))
                n+=3+round(max(0,math.log(ratio)))
        else:
            if size>1:n+=1
            if size==1 and m[0]+m[1] and sum(e['bits'][:2])==1:
                if (m[0] and e['bits'][0]==0) or (m[1] and e['bits'][1]==0):
                    ratio=ratios(z,m)
                    v=max(.9,min(10.,1.3*math.sqrt(ratio)))
                    n+=1+round(max(0,math.log(ratio)))
        sc.append(v);nn.append(n)
    return nn,sc,None if radial else (4,1)
def verify_support(z):
    # Recompute the actual numerator orders. A coefficient may vanish at a
    # special angle but must never introduce a pole not covered by the weights.
    from v20ab_psfan import weights
    tab=tables(z)
    seen=set()
    hits=0;maxdiff=0
    for e in atlas():
        b=e['bits']
        atoms,_,_,extra,pre=weights(tuple(b))
        for m,old in zip(e['M'],e['orders']):
            tag=(tuple(b),tuple(m))
            if tag in seen:continue
            seen.add(tag)
            ray=np.array([a*(1-2*t) for a,t in zip(m,b)],np.int32)
            for k,d in tab.items():
                v=int(np.min(ray@d['exps']))+sum(a*h*t for a,h,t in zip(m,d['odds'],b))
                loss=sum(atoms[k[:2]+a if a in ('E','V','md','me') else a].val(m)*q for a,q in d['den'].items())
                if k in extra:loss+=extra[k].val(m)
                a=v-loss+pre.val(m)+sum(m)-1
                if a<min(0,min(old.values())):raise ArithmeticError((z,k,tag,a))
                hits+=a<0;maxdiff=max(maxdiff,abs(a-old[k]))
    return dict(unique_rays=len(seen),negative_terms=hits,max_order_difference=maxdiff)
def evaluate_one(z,j,n,sc,lift,cut=4):
    e=atlas()[j]
    if j<40:
        a,d=chart(e,n,sc,lift=lift,embedded=cut,z=z)
        tails=d[:,-1]
    else:
        v,tails=regular(e,n,sc,lift=lift,cut=cut,z=z)
        a=np.array([0.,0.,0.,v])
    assert np.isfinite(a).all() and np.isfinite(tails).all()
    return dict(i=j,n=n,scale=sc,lift=lift,series=a.tolist(),tail=list(tails))
def solve(z,quality=0,radial=None):
    s=time.time()
    inds=list(range(134)) if radial is None else list(range(40)) if radial else list(range(40,134))
    charts=[]
    for j in inds:
        e=atlas()[j]
        n,sc,lift=setup(z,j,e,quality)
        charts.append(evaluate_one(z,j,n,sc,lift))
        if j in (39,133):print(z,j,np.sum([d['series'] for d in charts],0),round(time.time()-s,2),flush=True)
    return dict(z=z,quality=quality,charts=charts,seconds=time.time()-s)
def path(z,quality,tag=''):
    return ROOT/f'results/v20ab_PSfull_{label(z)}_{quality}{tag}.json'
def run(z,quality=0):
    for part,tag in [(True,'r'),(False,'g')]:
        dest=path(z,quality,tag)
        if not dest.exists():
            d=solve(z,quality,part)
            dest.write_text(json.dumps(d,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if not arg.startswith('-'):run(float(arg))
