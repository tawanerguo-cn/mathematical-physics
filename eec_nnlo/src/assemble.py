"""Assemble checked numerical and distribution metadata, never a partial full C."""
import json,csv
from pathlib import Path
import sympy as s
import mpmath as m
import endpoints as E
from distribution import terms
import lo,nlo
R=Path(__file__).resolve().parents[1]/'results'
def get(key):return json.loads((R/(key+'.json')).read_text())
def rows(key):
    with (R/(key+'.csv')).open() as f:return list(csv.DictReader(f))
def main():
    glob=terms()
    s0=s.sympify(get('moments_singlet_reduced')['V0_over_kappa'])
    proj=lambda y:s.expand(y).coeff(E.S)
    assert all(proj(t)==0 for t in E.small()+E.back())
    assert abs(float(s0)-get("singlet_self")['total']['V0_control_variate'])<.0004
    info=dict(NS_ff={k:[str(v) for v in x] if isinstance(x,list) else str(x) for k,x in glob.items()},
              S=dict(v0=str(s0),v1=str(proj(E.v1())),rate=str(proj(E.total(3))),small=[0]*3,back=[0]*6,
                     bulk='matched integral and QMC, no final GPL reduction for 4 and 5 bodies'),
              NS_remaining=dict(v0=None,bulk=None),C_full=None)
    (R/'completed_channels.json').write_text(json.dumps(info,indent=2))
    m.mp.dps=43
    table=[]
    for nf,sg,direct in zip(rows('nf2'),rows('singlet'),rows('bubbles_direct')):
        z=nf['z']
        assert m.mpf(z)==m.mpf(sg['z'])==m.mpf(direct['z'])
        row=dict(z=z,A_SU3=m.nstr(lo.A(z),19),B_SU3_nf5=m.nstr(nlo.B(z),19),
           Cff=nf['Cff'],Cff_direct=direct['Cff'],Cff_absolute_difference=m.nstr(abs(m.mpf(nf['Cff'])-m.mpf(direct['Cff'])),8),
           Cff_precision_shift=nf['C_precision_shift'],C_nf2_SU3_nf5=nf['Cff_SU3_nf5'],
           S_stripped=sg['S'],S_MC_se=sg['se'],C_singlet_SU3_nf5=sg['SU3_nf5'],C_singlet_MC_se_SU3_nf5=sg['SU3_nf5_se'],
           C_total_status='not computed')
        table.append(row)
    assert len(table)==9
    with (R/'EEC_NNLO_points.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=table[0].keys());w.writeheader();w.writerows(table)
    print('closed forms, nine angles, singlet MC and missing channels verified')
if __name__=='__main__':main()
