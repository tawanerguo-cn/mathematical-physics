"""Follow-up on the two largest standardized pole residuals. No production values updated."""
from v20ninepair_base import single
if __name__=='__main__':single()
from v20ninepair import read,refs,stats,sobol,sample,pair,TAGS
from v20np5b import pivot,point,fresh,radii
import numpy as np

def corner(z,tag,bits,seed,ori):
    # At t=u=0 there are three continuous energy variables and nine charts.
    # The azimuthal harmonics have already been averaged in the exact face kernel.
    mode=3 if tag=='main'else 4
    p=(1.25,1.25,1.2,1.2,1.9)
    spread=.45 if mode==3 else .8
    u=np.full((1<<bits,8),.45)
    u[:,[0,1,2,5]]=sobol(4,seed,bits)
    x=pivot(u,powers=p,orientation=ori,options=fresh,spread=spread,profile=0)
    _,inv=radii(u[:,3:5],x[:,12],p,0)
    J=x[:,-1]*inv.prod(1)
    # All radial Jacobians cancel on this face.
    x[:,8:10]=.75
    y=point(x,z,full=2,spin=1,tol=1.e-5,mode=mode,power=0,color=2)
    v=J*y[:,9:12].sum(1)
    # Reuse neither the radial profiles nor the original angular nodes.
    j=np.r_[np.arange(4),np.argmax(abs(v))]
    q=u[j].copy();q[:,3:5]=.3;q[:,6:8]=.79
    val=sample(q,z,2,mode,(p,spread,0,0),ori,3,1.e-5,np.array(refs(z)['B'][1]))[0][:,9]
    np.testing.assert_allclose(val,v[j],rtol=2.e-11,atol=1.e-9)
    return float(v.mean())

def run(count=8,bits=15):
    d=read()
    ids={r['seed']for trial in d['runs'].values()for k in ('Q','FFA','FAA')for t in TAGS for r in trial[k][t]}
    for j,(z,block,k) in enumerate(((.9,'B',2),(.99,'Q',0))):
        ref=refs(z)[block][1][k]
        old=d['points'][str(z)]['FAA']
        print('production',z,block,'ref',ref,'residual',old[block+'_residual'][k],'se',old[block+'_residual_se'][k],flush=True)
        allvals=[]
        for g,tag in enumerate(TAGS):
            vals=[]
            for i in range(count):
                seed=813704321+j*100003+g*20011+i*811
                assert seed not in ids
                ids.add(seed)
                if j:
                    v=pair(z,tag,bits,seed,i%2,dual=False)['values']['FAA']['mean'][1]
                else:v=corner(z,tag,bits,seed,i%2)
                vals.append(v)
            allvals+=vals
            print(z,tag,'fresh',stats(vals),flush=True)
        f=stats(allvals)
        print('fresh',z,block,f,'residual',f['mean']-ref,'ratio',(f['mean']-ref)/f['se'],flush=True)
def paired(count=8,bits=16):
    # Common randomized points within each contrast, independent of the initial
    # and follow-up single-map samples. The first column is the finite value.
    z=.99;ref=np.asarray(refs(z)['Q'][1])
    total=[]
    for g,tag in enumerate(TAGS):
        rows=[]
        for i in range(count):
            seed=702139181+g*100003+i*9281
            block=[]
            for dual in (False,True):
                t=pair(z,tag,bits,seed,i%2,dual)
                row=t['values']['FAA']
                b=np.asarray(row['mean'])[[0,1,3,4]]
                b[1:]-=ref;block.append(b)
            rows.append(block);print(tag,i,np.round(np.array(block)[:,:2],5),flush=True)
        total+=rows
        a,b=np.asarray(rows).transpose(1,0,2)
        print(tag,'paired deltas',stats(b-a),flush=True)
    a,b=np.asarray(total).transpose(1,0,2)
    for text,v in [('plain',a),('new',b),('paired average',(a+b)/2),('paired difference',b-a)]:
        print(text,stats(v),flush=True)
if __name__=='__main__':
    import sys
    if '--paired'in sys.argv:paired()
    else:run()
