"""Verify the split, detector exchange and the ratio charts at positive rationals."""
from v20rfbeam_extra_base import pattern,split,orientation,make_input,results,json
from v20rfbeam_extra_axis import ratio
from v20rfbeam_extra import archive,assemble
from v20rfseven import Chart,check,Q,Rat,Set
from math import prod
import sympy as s

def evaltable(D,E,L):
    F=Set(D)
    vals=[]
    for fn in F.keys:
        v=sum(Q(c)*prod(k**i for i,k in zip(t,L)if i)for t,c in fn)
        assert v>0
        vals.append(v)
    twist=prod(q**int(D[f][0,0])for f,q in zip(F.keys,vals))
    powers={}
    def at(i,n):
        if (i,n)not in powers:powers[i,n]=vals[i]**n
        return powers[i,n]
    val=Rat([])
    for u,w in E.items():val+=w*prod(at(i,n)for i,n in enumerate(u)if n)
    return twist,val

def verify():
    A=assemble()
    leaves=json.loads((results/'v20rfbeam_extra_leaf.json').read_text(encoding='utf8'))
    counts,T=split();T=orientation(T)
    out={}
    for k,L in T.items():
        if k not in ('23_11','01_13','12_11'):continue
        p,K=pattern(k)
        a,h=(0,7)if k=='01_13'else (1,9)
        R=Chart(p,(K,))
        for c,M in L.items():
            D,E,var=R.lean(R.expression(make_input(M)))
            G,F=ratio(D,E,var,a,h)
            scale=leaves.get(k+'_'+str(c)+'_1',{}).get('mode')=='scale'
            if scale:G,F=ratio(G,F,var,2,0)
            for d in (5,11):
                x=[Q(j+d,j%4+d+1)for j in range(12)]
                w0=x.copy();jac=Q(1)
                if scale:
                    w0[2]=x[2]/(1+x[0]);w0[0]=w0[2]*x[0]
                    jac*=x[2]/(1+x[0])**2
                y=w0.copy();y[a]=w0[a]/(1+w0[h]);y[h]=y[a]*w0[h]
                v,z=evaltable(D,E,y)
                w,t=evaltable(G,F,x)
                assert v==w
                q=z*(jac*w0[a]/(1+w0[h])**2)
                assert t.prec>=8 and q.prec>=8
                assert all(t[i]==q[i]for i in range(8)),(k,c,d)
            out[k+'_'+str(c)]=dict(tested_positive_points=2,laurent_inputs=8,terms=len(F),scale=scale)
    records=archive()
    for key,t in records.items():
        if not t.get('parts'):continue
        for part in t['parts']:
            assert leaves[part]['sha256']==t['sha256']
            assert not leaves[part]['audit']['bad']
        for j,value in t['b'].items():
            assert not s.expand(sum(s.sympify(leaves[part]['b'].get(j,'0'))for part in t['parts'])-s.sympify(value))
    for c,v in A['b'].items():
        for j,y in v.items():
            assert not s.expand(16*A['spectrum_b'][c][j]-y)
            assert not s.expand(sum(t['b'][j]for t in A['after_split'].values()if t['c']==c)-y)
    assert all(not t['audit']['bad']for t in archive().values())
    fan=json.loads((results/'v20rfbeam_fan.json').read_text(encoding='utf8'))
    m=[t['min_m']for u in fan['supports']for t in u['zero_slope']]
    assert min(m)>0
    ans=dict(counts=A['counts'],inputs=A['total_records'],ratio=out,checked_sum_orders=8,
             total_rays=fan['total_rays'],zero_slope=len(m),min_intercept=min(m))
    (results/'v20rfbeam_extra_check.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print(ans)
if __name__=='__main__':verify()

