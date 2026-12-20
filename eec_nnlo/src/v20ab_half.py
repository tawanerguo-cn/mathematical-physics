"""Reassemble the FFf half-angle coefficient from finite sums, with pole checks."""
from pathlib import Path
import json,math
ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'
def read(s):
    return json.loads((RESULTS/f'v20ab_{s}.json').read_text(encoding='utf-8'))
def total(rows):
    return [math.fsum(r['series'][k] for r in rows) for k in range(len(rows[0]['series']))]
def primary(alt):
    data=read('pptensor_40' if alt else 'pptensor_42m')['charts']
    sub=read('pptensor_refine_54' if alt else 'pptensor_refine_58')['charts']
    for p in sub:
        i,=[j for j,v in enumerate(data) if all(v[k]==p[k] for k in ('kind','bits','M'))]
        data[i]=p
    assert len(data)==36
    return total(data)
def secondary(alt):
    data=read('sstotal_alt_all' if alt else 'sstotal_main_all')['charts']
    sub=read('sstotal_refine')
    for p in sub[int(alt)::2]:
        item,=[r for r in data if r['high'] and r['i']==p['i']]
        item['value']=p['value']
    halves=[math.fsum(r['value'] for r in data if int(r['high'])==hi)/2 for hi in (0,1)]
    assert len(data)==40
    return halves
def radial(alt):
    if alt:return total(read('psradial_20')['charts'])
    data=read('psradial_embed')['charts']
    for p in read('psradial_refine')['charts']:data[p['i']]=p
    assert len(data)==40
    return total(data)
def regular():
    prior=read('pssum_18m')['charts']
    second=read('psregular_18_scaled')['charts']
    rows={r['i']:r['value'] for r in second}
    assert set(rows)==set(range(40,134))
    steps=[math.fsum(t['series'][-1] for t in prior[40:]),math.fsum(rows.values())]
    for name in ('main','alt'):
        patch=read('psadapt_'+name)['charts']
        rows.update({r['i']:r['value'] for r in patch})
        steps.append(math.fsum(rows.values()))
    return steps
def assemble():
    rest=next(v for v in read('closure') if v['z']==.5)
    approx=regular()
    pp=primary(False);pp2=primary(True)
    ps=radial(False);ps2=radial(True)
    ps[-1]+=approx[-1];ps2[-1]+=approx[-2]
    ss=secondary(True);ss2=secondary(False)
    allc=[a+b for a,b in zip(pp[1:],ps)]
    allc[-1]+=sum(ss)
    expected=rest['expected_poles_minus3_to_minus1']
    diff=[a-b for a,b in zip(allc,expected)]
    assert max(abs(d) for d in diff)<2e-9
    full=rest['known_except_real_series']+allc[-1]
    alt=rest['known_except_real_series']+pp2[-1]+ps2[-1]+sum(ss2)
    prev=next(v for v in read('transfer') if v['z']==.5)
    oldps=math.fsum((v['PS']-ps[-2]+ps[-3]*math.log(v['u']))*v['weight'] for v in prev['nodes'])
    oldpp=math.fsum(v['bracket']*v['weight'] for v in prev['nodes'])-oldps-float(rest['spherical_contact'].split()[0][1:])
    oldss=next(v for v in read('hcomplete') if v['z']==.5)['RR_SS']
    assert abs(oldpp+oldps+oldss-rest['real_series_reference_from_quadrature'])<1e-9
    return dict(z=.5,normalization='Born, (alpha_s/(2*pi))^3, d/dz',colour='C_F^2 T_F n_f',
       primary_nu_minus4_to_zero=pp,primary_alt=pp2,PS_nu_minus3_to_zero=ps,PS_alt=ps2,
       PS_40_radial=radial(False),PS_94_regular_convergence=approx,SS_low_high=ss,SS_alt=ss2,
       full_real_nu_minus3_to_zero=allc,expected_poles=expected,pole_differences=diff,
       known_except_real=rest['known_except_real_series'],FFf=full,FFf_alt=alt,
       alt_difference=full-alt,sum_abs_block_changes=abs(pp[-1]-pp2[-1])+abs(ps[-1]-ps2[-1])+sum(abs(v-w) for v,w in zip(ss,ss2)),
       original_mass_quadrature=dict(primary=oldpp,PS=oldps,SS=oldss,FFf=rest['FFf_reassembled']),
       note='Finite-sum convergence diagnostics only. The alternative reuses nonrefined regular charts. No rigorous final error bound.')
if __name__=='__main__':
    d=assemble()
    (RESULTS/'v20ab_half.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(d,indent=2))
