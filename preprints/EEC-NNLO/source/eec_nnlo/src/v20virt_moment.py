"""Endpoint moments of the R4 regulator debit, no changes to matched H3."""
from collections import defaultdict
from flint import arb,ctx
import json
from v20virt_gpl import _private,engine,archive,constants,enclose,root
vv=_private('v20vv_moment')
vv.vv=engine
vv.LAYERS=tuple(kind+'_'+c for kind in ('S','C')for c in engine.COLORS[:6])
def source(n):
    rows=defaultdict(list)
    factors=(arb(1),arb(1),*constants(n))
    for kind,power,ch,terms in archive()['rows']:
        if kind!='operator':continue
        name=('C' if power==-4 else 'S')+'_'+ch
        for a,row in enumerate(terms):
            for i,k,l,j in row:
                rows[a,i].append((name,(2 if a==3 else 1)*factors[power+4],k,l,j))
    return {'operator':rows}
def table(n=230,dps=74):
    with ctx.workdps(dps):
        p=source(n)
        initial=vv.anchor(p,n)
        values={};check={}
        for side in [0,1]:
            g,w=vv.numerator(p,side,n,initial,True)
            # Compare at the common fold u=1/2, where z=16/25 exactly.
            if not side:target=enclose('.64',18)
            y=vv._pointcheck(g,w,side,arb(1),n)
            assert all(x.overlaps(y[k])for k,x in zip(vv.LAYERS,target.flat))
            stats={}
            for name in vv.WEIGHTS:
                part,shift,pp=vv._integrals(g,w,side,name,n)
                reg=(name=='M0' and not side)or(name=='M1' and side)
                vanishing=[x for c in pp for row in pp[c]for x in (row[:-1] if reg else row)]
                assert all(x.contains(0)for x in vanishing)
                stats[name]=dict(max_apparent_pole=max(x.abs_upper()for x in vanishing).str(6),
                    regulator_shift=[shift[k].str(29) for k in vv.LAYERS])
                if name not in values:values[name]=part
                else:
                    for k in vv.LAYERS:values[name][k]+=part[k]
            check[side]=stats
        result={}
        for name in vv.WEIGHTS:
            v=values[name]
            assert v['S_Fff'].contains(0)
            if name=='C':
                exact=(4*arb.pi()**2-33)*520/81
                assert (v['C_Fff']-exact).contains(0)
            assert all(x.rad()<arb('1e-16')for x in v.values())
            result[name]=dict(soft=[v[k].str(36)for k in vv.LAYERS[:6]],
                              collinear=[v[k].str(36)for k in vv.LAYERS[6:]],
                              sum=[(v[a]+v[b]).str(36)for a,b in zip(vv.LAYERS[:6],vv.LAYERS[6:])])
            print(name,result[name]['sum'],flush=True)
        return dict(scope='R4 regulator debit from raw four-parton finite part. Open angle, M0=FP z^lambda(1-z), M1=FP z(1-z)^lambda, C=6z(1-z). No contact terms.',
                    order=n,dps=dps,colors=engine.COLORS[:6],moments=result,endpoints=check)
if __name__=='__main__':
    (root/'results/v20virt_moment.json').write_text(json.dumps(table(),indent=1)+'\n',encoding='utf-8')
