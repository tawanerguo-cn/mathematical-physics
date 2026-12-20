"""FAf Born-normalized GS & SS at z=1/2,1/4,3/4. No counterterms included."""
from pathlib import Path
from fractions import Fraction
from v20nags_sum import evaluate
import v20nags_pole as pole
import v20nags_soft as soft
import numpy as np
import json, time
root=Path(__file__).resolve().parents[1]
def run(z=Fraction(1,2)):
    z=Fraction(str(z))
    if z not in [Fraction(i,4)for i in (1,2,3)]:raise ValueError(z)
    half=z==Fraction(1,2)
    start=time.time()
    check_g=[pole.numeric(n,3,z) for n in (64,96)]
    check_s=[soft.residue(n,2,float(z)) for n in (36,48)]
    cs=root/'results'/'v20nasoft.json'
    soft_ref=json.loads(cs.read_text(encoding='utf8'))['samples'][-1]['values']['SS'][0][-1] if half and cs.exists()else check_s[-1]
    print('independent refs',check_g,check_s,soft_ref,flush=True)
    cfg=[(20,1,2),(24,.83,2),(26,.94,1.9),(28,1,2)] if half else [(18,.94,2),(26,1,2)]
    hist=[]
    for n,scale,p in cfg:
        r=dict(n=n,scale=scale,nonradial_power=p)
        for gs,name,ref in [(False,'SS',soft_ref),(True,'GS',check_g[-1])]:
            powers=(p,2,p,p)if gs else (p,p,p,2)
            rows=np.array([evaluate(gs,i,n,powers=powers,scale=scale,z=z)[1:] for i in range(3)])
            assert np.isfinite(rows).all()
            val=rows.sum(axis=0)
            print(n,name,val,val[0]-ref,round(time.time()-start,1),flush=True)
            r[name]=dict(parts=rows.tolist(),pole=val[0],finite=val[1],pole_minus_reference=val[0]-ref)
        hist.append(r)
    out=dict(channel='FAf',order='Born, a^3 dz, Q^2=1, s^nu t^delta, delta first',z=float(z),
             terms='Raw R. GS includes both secondary legs, SS counted once.',
             GS_reference=dict(n=[64,96],massless_gg=check_g),
             SS_reference=dict(n=[36,48],soft_angular=check_s,soft_full=soft_ref if half else None),
             columns=['pole','finite'],samples=hist)
    for name in ['GS','SS']:
        a,b=hist[-1][name],hist[-2][name]
        coeffs=np.zeros((2,4))
        coeffs[(1,2) if name=='GS' else (0,3)]=a['pole']
        coeffs[1,3]=a['finite']
        out[name]=dict(delta=[-1,0],nu=[-3,-2,-1,0],coeffs=coeffs.tolist(),
                       last_change=a['finite']-b['finite'])
    stem='half' if half else str(z).replace('/','_')
    (root/f'results/v20nags_{stem}.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:] or ['1/2']:
        run(arg)

