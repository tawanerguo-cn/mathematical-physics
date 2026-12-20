"""Assemble the independent six side points with the three central results.
Keep original low-order failures as diagnostics. Never splice different angles.
"""
from v20ninesing import *
if __name__=='__main__':guard()
import v20sing_total as api
import csv
from math import fsum
ANGLES=('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99')
KEYS=('ggg','qqg','Bqq','Bgg','Bqg','F','GP','RR')
def original(z):
    if z=='0.25':
        A=read(RESULT/'v20threepoints_s.json')
        return (A['low'],A['high'],'v20threepoints_s.json')
    A=read(RESULT/'v20sing_total.json')['points'][z]
    return (A['levels'][1],A['high'],'v20sing_total.json')

def same_gg(z):
    h=Fraction(z)
    series=read(RESULT/'si3series.json')
    assert series['nodes']==[32,56,84]
    row=next(r for r in series['rows']if Fraction(r['z'])==h)
    values=[float(v[-1])for v in row['values']]
    return values,float(row['abs_diff'])

def estimates(z,raw):
    h=Fraction(z)
    vv,src=api.three(h)
    gg,cross_gg=same_gg(z)
    raw['Bgg']=dict(nodes=[32,56,84],values=gg,source='si3series.json',difference_from_si3spectrum=cross_gg)
    def make(choice):
        bk,bq,f0,g,r=(raw[choice[t]]for t in ('Bqq','Bqg','F','GP','RR'))
        b=bk.get('Bqq',bk.get('value'))
        g0=g['value']
        bb=fsum([b,bq['value'],gg[choice['Bgg']]])
        ref=dict(z=str(h),level=choice['level'],**vv,Bqq=b,Bqg=bq['value'],Bgg=gg[choice['Bgg']],box=bb,
                 F_same=f0['same'],F_cross=f0['cross'],F=f0['total'],GP=g0,
                 F_orders=list(f0['n']),F_phase_error=f0['phase_error'],Bqg_order=bq['n'],
                 sources=dict(three=src,Bqq=choice['Bqq'],Bqg=choice['Bqg'],F=choice['F'],GP=choice['GP'],
                              Bgg='si3series.json order '+str([32,56,84][choice['Bgg']])))
        ref['nonreal']=fsum([*vv.values(),bb,f0['total'],g0])
        return api.from_estimate(ref,r,choice['RR'])
    lo=dict(Bqq='spin0',Bqg='Bqg0',Bgg=1,F='F0',GP='GP0',RR='RR0',level='lower')
    hi=dict(Bqq='spin1',Bqg='Bqg1',Bgg=2,F='F1',GP='GP1',RR='RR1',level='higher')
    middle=make(dict(hi,level='middle'))
    for k in ('F','Bqg','GP','spin'):
        for j in (2,3):
            if k+str(j) in raw:hi[k if k!='spin' else 'Bqq']=k+str(j)
    for j in (1,2,3):
        key='Bqq'+str(j)
        if key in raw and raw[key]['residual']<1.e-5:hi['Bqq']=key
    # Hold out the tangent map, independently seeded after the
    # ordinary and asinh results. It never replaces the reported center.
    for j in (1,3,4):
        if 'warp'+str(j)in raw:hi['RR']='warp'+str(j)
    return make(lo),make(hi),middle

def resolve(z,raw,old):
    if z in SIDES:
        low,high,middle=estimates(z,raw)
        src='v20ninesing_checks.json'
        label='recoil sectors + randomized Sobol. Shared three-body amplitudes and Bgg moment table.'
    else:
        low,high,src=original(z)
        label='saved central levels and high-statistics RR'
    for row in (low,high):
        assert Fraction(row['z'])==Fraction(z)
        assert math.isclose(row['total'],fsum(row[t]for t in KEYS),abs_tol=1.e-14,rel_tol=1.e-13)
    delta={t:high[t]-low[t] for t in (*KEYS,'nonreal','total')}
    a=old[z]
    d=dict(z=float(z),total=high['total'],low=low['total'],abs_delta=abs(delta['total']),
           nonreal=high['nonreal'],abs_delta_nonreal=abs(delta['nonreal']),
           rr_sampling_se=high['rr_sampling_se'],rr_half_difference=high['rr_half_difference'],
           rr_phase_error=high['rr_phase_error'],F_phase_error=high['F_phase_error'],
           sum_abs_block_changes=fsum(abs(delta[k]) for k in KEYS),
           SU3_nf5=high['SU3_nf5'],method=label,source=src,
           error_type='RR scramble SE only. Level changes and residuals are empirical. No full error bound.',
           comparison_total=float(a['S']),comparison_se=float(a['SE']),
           comparison_difference=high['total']-float(a['S']))
    d['comparison_combined_se']=math.hypot(d['comparison_se'],d['rr_sampling_se'])
    d['comparison_five_difference']=high['RR']-float(a['five'])
    d['comparison_four_difference']=high['nonreal']-high['ggg']-high['qqg']-float(a['four'])
    d['diagnostic_flags']=[]
    if abs(d['comparison_difference'])>3*d['comparison_combined_se']:
        d['diagnostic_flags'].append('Archived independent scramble differs by more than three combined sampling SE. Inspect the five-particle channel.')
    if abs(d['rr_half_difference'])>2*d['rr_sampling_se']:
        d['diagnostic_flags'].append('The full-to-half scramble change exceeds twice the scramble SE.')
    details=dict(low=low,high=high,delta=delta,raw=raw)
    if z in SIDES:
        bq=raw[high['sources']['Bqg']]
        spins=[v for k,v in sorted(raw.items())if k.startswith('spin')]
        ang=spins[-1]
        assert ang['z']==float(z)
        for k,v in raw.items():
            if k in ('Bgg','warp0'):continue
            assert Fraction(str(v.get('point',v.get('z'))))==Fraction(z),(z,k)
        trials=[v for k,v in sorted(raw.items())if k.startswith('Bqq')]
        best=trials[-1]
        details['checks']=dict(Bgg_spin_minus_series=ang['Bgg']-high['Bgg'],GP_spin_minus_azimuth=ang['GP']-high['GP'],
            Bqq_spin_minus_transport=ang['Bqq']-best['value'],Bqq_transport_residual=best['residual'],
            Bqq_accepted=high['sources']['Bqq'].startswith('Bqq'),spin_phase_error=ang['phase_error'],
            Bqg_mixed_abs=bq['precision_change'],Bqg_acb_abs=bq['acb_abs'])
        details['middle']=middle
        d['middle']=middle['total']
        d['abs_delta_vs_middle']=abs(high['total']-middle['total'])
        d['abs_nonreal_vs_middle']=abs(high['nonreal']-middle['nonreal'])
        d['abs_rr_vs_middle']=abs(high['RR']-middle['RR'])
        d['sum_abs_rr_channel_delta_vs_middle']=fsum(abs(high[t]-middle[t])for t in ('RR_same','RR_cross','RR_qg'))
        d['middle_rr_sampling_se']=middle['rr_sampling_se']
        d['Bqq_transport_accepted']=details['checks']['Bqq_accepted']
        d['Bqq_method']=('elliptic transport n='+str(best['order']))if d['Bqq_transport_accepted']else 'folded long-double BDK spinors'
        d['Bqq_spin_delta']=abs(ang['Bqq']-raw['spin0']['Bqq'])
        d['Bqq_transport_residual']=best['residual']
        d['Bqq_transport_gap']=abs(details['checks']['Bqq_spin_minus_transport'])
        rr=raw[high['sources']['RR']]
        d['RR_method']=rr.get('variant','standard')
        d['RR_controls']=high['rr_controls']
        d['RR_radial_abs_mean']=rr.get('radial_abs_mean')
        d['rr_phase_rel_error']=high['rr_phase_error']/rr['phase_exact']
        gps=[v for k,v in sorted(raw.items())if k.startswith('GPfold')]
        if gps:
            details['checks']['GP_warp_minus_azimuth']=gps[-1]['total']-high['GP']
            details['checks']['GP_warp_phase_error']=gps[-1]['phase_error']
            d['GP_crosscheck_abs']=abs(details['checks']['GP_warp_minus_azimuth'])
        else:d['GP_crosscheck_abs']=abs(details['checks']['GP_spin_minus_azimuth'])
        d['RR_peak']=rr['peak']
        d['Bqq_transport_order']=best['order']
        d['RR_peak_definition']='maximum absolute summed sample' if 'variant'in rr else 'maximum absolute channel sample'
        if 'warp2' in raw:
            hold=raw['warp2']
            d['alternate_RR']=hold['mean']['total']
            d['alternate_RR_sampling_se']=hold['se']['total']
            d['alternate_RR_difference']=hold['mean']['total']-high['RR']
        if d['abs_delta_nonreal']>d['rr_sampling_se']:
            d['diagnostic_flags'].append('Low-to-high change outside RR exceeds the high RR scramble SE. The comparison with the middle setting is listed separately.')
        if not d['Bqq_transport_accepted']:
            d['Bqq_caution']='Low-order elliptic transport excluded. Bqq uses the spinor quadrature.'
    return d,details

def assemble(use_archive=False,publish=True):
    with (RESULT/'v20sing_nine.csv').open(encoding='utf-8')as f:old={r['z']:r for r in csv.DictReader(f)}
    src=RESULT/'v20ninesing_checks.json'
    prior=read(src)['points'] if use_archive else None
    T=[];D={}
    for z in ANGLES:
        if prior:raw=prior[z]['raw']
        else:raw={k+str(j):read(path(z,k,j)) for k in ('Bqq','Bqg','GP','F','RR','spin','warp','GPfold') for j in range(5) if path(z,k,j).is_file()}
        from v20ninesing_fold import folded
        for key,val in raw.items():
            if key.startswith("spin"):folded(val)
        row,D[z]=resolve(z,raw,old)
        T.append(row)
        print(z,row['total'],row['rr_sampling_se'],row['abs_delta'],row['abs_delta_nonreal'],row['comparison_difference'],flush=True)
    x=read(RESULT/'v20threepoints.json')['points']
    for row in T:
        z=str(row['z'])
        if z in x:assert row['total']==x[z]['Born']['stripped']['S']
    doc=dict(normalization='Ordered Born dz, coefficient of a^3 kappa, a=alpha_s(Q)/(2 pi). SU3_nf5 multiplies by 40/99.',
             reliability='Upper and lower finite estimates. rr_sampling_se applies only to the five-particle randomized average. abs_delta is the absolute change between two settings. Neither bounds the total error.',
             comparison='v20sing_nine.csv uses a separate local-recoil four- and five-particle scramble, sharing three-body inputs. Never used to select totals.',
             settings='The six side points share per-level Sobol scrambles across z. Different levels use disjoint scrambles. A peak uses one of the two explicitly labelled conventions.',
             details='v20ninesing_checks.json',S=T,points={str(row['z']):row for row in T})
    if not use_archive:
        record(src if publish else DATA/'checks.json',dict(scope='Sector diagnostics and finite input levels. Rejected low-order transports are retained for audit only.',points=D))
        record((RESULT/'v20nine_S.json')if publish else (DATA/'pilot.json'),doc)
    return doc

if __name__=='__main__':assemble('--archive'in sys.argv,'--publish'in sys.argv)
