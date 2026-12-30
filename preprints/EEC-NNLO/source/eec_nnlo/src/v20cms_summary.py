"""Moment assembly in two consistent recoil conventions; no endpoint bins or fitting."""
from v20cms import *
def read_json(name):return json.loads((RES/(name+'.json')).read_text(encoding='utf8'))
def assemble(H3,a,b):
    h5=b['H5global'];shift=a['GQ']-a['GP']
    same=fsum([H3,a['B'],a['F'],a['GP'],h5,shift])
    physical=fsum([H3,a['B'],a['F'],a['GQ'],h5])
    assert abs(same-physical)<1e-14
    return dict(H3=H3,B=a['B'],F=a['F'],GP=a['GP'],GQ=a['GQ'],GQ_minus_GP=shift,
                H4_P=a['H4'],H4_Q=a['H4global'],H5_Q=h5,H5_P_from_shift=h5+shift,
                H45=fsum([a['H4global'],h5]),S=physical,SU3_nf5=physical*40/99,
                H4_rule=a['orders'],H5_rule=b['orders'],energy=b['energy'],
                H4_phase_error=a['phase']-1/12,H5_base_phase_error=b['phase']-1/12,
                H4_unitC_error=a['unitC']-(119/12-np.pi**2))
def summary():
    raw=read_json('v20hard_c');H3=float(raw['decimal']['S'])
    h4={a['orders'][0]:a for a in read_json('v20cms_hsmooth') if a['smooth']==[2]}
    h5={b['orders'][0]:b for b in read_json('v20cms_high') if b['energy']==1}
    stages=[assemble(H3,h4[n],h5[m])for n,m in ((8,6),(10,7),(12,8))]
    h=stages[-1]
    pilot=read_json('v20cms_h4pilot')[-1];old=read_json('singlet_moments')['Cpar']
    dx=h['S']-old['S']
    report=dict(scope='Full singlet C moment. Born dz, stripped of a^3 kappa. H5 directly uses global recoil Q, P follows from the finite insertion shift.',
        exact_H3=raw['expression']['S'],decimal_H3=raw['decimal']['S'],notation=raw['notation'],
        primary=h,stages=stages,independent_direct_H4=pilot,
        diagnostic=dict(change_S_vs_previous=h['S']-stages[-2]['S'],
            change_H4_Q_vs_previous=h['H4_Q']-stages[-2]['H4_Q'],
            change_H5_Q_vs_previous=h['H5_Q']-stages[-2]['H5_Q'],
            change_H5_Q_vs_order6=h['H5_Q']-stages[-3]['H5_Q'],
            change_H4_P_direct=h['H4_P']-pilot['H4'],
            comparison_file='singlet_moments.json',prior=old['S'],prior_se=old['se'],
            difference=dx,difference_over_prior_se=dx/old['se'],
            caution='All finite-level differences are empirical. The random standard error belongs to the independent prior, not to the present calculation. No certified truncation error for the full moment.'))
    save('_summary',report)
    return report
if __name__=='__main__':
    st=summary()
    print(st['primary']);print(st['diagnostic'])
