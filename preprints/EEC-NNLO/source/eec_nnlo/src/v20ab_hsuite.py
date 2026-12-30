"""Assemble the PP interference and compare its residue and finite part with two existing calculations."""
from v20ab_hpp import run,ROOT,ctx,arb,json
spec={
    .5:([3,2.3,2.3],48,'1e-22'),
    .25:([3,2.3,2.3],48,'1e-16'),
    .75:([2.6,2.,2.],48,'1e-16'),
    .1:([3,2.3,2.3],48,'1e-16'),
    .05:([3,2.3,2.3],48,'1e-16'),
    .01:([3,2.6,2.6],48,'1e-16'),
    .9:([2.,1.8,1.8],64,'1e-13',[(.562,1),(1.779,3.162),(1.779,.562)]),
    .95:([2.,1.6,1.6],64,'1e-13',[(.473,1),(2.114,4.472),(2.114,.473)]),
    .99:([2.,1.3,1.3],64,'1e-13',[(.316,1),(3.165,10),(3.165,.316)]),
}
def compute(z):
    rhos,m,goal,*extra=spec[z]
    scales=extra[0] if extra else [(1,1)]*3
    out=run(z,[(r,m,*s) for r,s in zip(rhos,scales)],goal=goal,dps=74)
    assert out['certified']
    raw=json.loads((ROOT/'results/primary_h.json').read_text(encoding='utf-8'))['points']
    ref=next(x for x in raw if x['z']==z)['PP'][-1]
    fine=json.loads((ROOT/'results/v20ab_join_L2_44q.json').read_text(encoding='utf-8'))
    full=next(x for x in fine if x['z']==z)
    with ctx.workdps(45):
        pole,fp,loc=[float(arb(out[k])) for k in ('pole','fp','with_local')]
    fixed_mass=sum(r['w']*(r['hpp']-pole) for r in full['virtual'])
    out.update(pole_minus_v2=pole-ref['mean'][3],local_minus_v2=loc-ref['mean'][1],
          fp_from_fixed_mass=fixed_mass,fp_minus_fixed_mass=fp-fixed_mass,
          full_replace_HPP=full['full']-fixed_mass+fp)
    return out
if __name__=='__main__':
    import sys
    filename=ROOT/'results/v20ab_hpp.json'
    out=json.loads(filename.read_text(encoding='utf-8')) if filename.exists() else []
    for z in list(map(float,sys.argv[1:])) or spec:
        if any(v['z']==z for v in out):continue
        val=compute(z)
        print(z,val['fp'],val['local_minus_v2'],val['fp_minus_fixed_mass'],flush=True)
        out.append(val)
        filename.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
