"""Collect channel estimates and *separate*, non-additive subresults. Never fill a missing color."""
from pathlib import Path
from decimal import Decimal as Q, getcontext
import json,csv
from math import isclose
base=Path(__file__).resolve().parents[1]/'results'
dest=base/'EEC_NNLO_v3.csv'
def source(name):
    with (base/name).open() as f:return {Q(r['z']):r for r in csv.DictReader(f)}
def read(name):return json.loads((base/name).read_text())
def assemble():
    getcontext().prec=45
    nf=source('nf2.csv');v=source('EEC_CF2Tnf_points.csv');s=source('singlet3_angles.csv')
    p={Q(t['z']):t for t in read('series3.json')['points']}
    q={Q(k):t for k,t in read('ca3_laurent.json')['points'].items()}
    decay={(Q(t['z']),t['label']):t['laurent'] for t in read('cdr_decay_pp.json')['points']}
    assert len(s)==9 and set(s)==set(nf)==set(v)==set(p)==set(q)
    for z in sorted(s):
        a,b,c,d,e=nf[z],v[z],s[z],p[z],q[z]
        assert isclose(float(a['Cff_SU3_nf5']),float(a['Cff'])*25/3,rel_tol=1e-13)
        assert isclose(float(b['SU3_nf5_CF2Tnf']),float(b['CF2Tnf_estimate'])*40/9,rel_tol=1e-13)
        assert isclose(float(c['SU3_nf5']),float(c['S'])*40/99,rel_tol=1e-13)
        assert abs(Q(d['base'])-sum(Q(d[k]) for k in ('V','minus2X','threehalfBf','D3'))+Q(10)*(Q(d['F0'])+Q(d['H0']))/9)<Q('1e-17')
        r=dict(z=z,C_total='INCOMPLETE',Fff_exact_eval=a['Cff'],FFf_QMC_v2=b['CF2Tnf_estimate'],
             FFf_stat=b['mc_se'],FFf_mirror=b['mirror_estimate'],FFf_mirror_stat=b['mirror_mc_se'],
             S_QMC_v3=c['S'],S_stat=c['SE'],SU3_nf5_Fff=a['Cff_SU3_nf5'],SU3_nf5_FFf=b['SU3_nf5_CF2Tnf'],
             SU3_nf5_FFf_stat=b['SU3_nf5_mc_se'],SU3_nf5_S=c['SU3_nf5'],SU3_nf5_S_stat=c['SU3_nf5_se'],
             sub_FFf_base=d['base'],sub_FFf_u_residue=d['u_residue'],sub_X=-Q(d['minus2X'])/2,
             sub_D3=d['D3'],sub_F0=d['F0'],sub_H0=d['H0'],sub_S_gg_box=c['box_gg'],
             bare_FAf_qqgg_loop_pole=e[0],bare_FAf_qqgg_loop_finite=e[1])
        for k in ('FFf','FAf'):
            for j,t in enumerate(decay[z,k]):r['bare_'+k+'_55_PP_eps'+str(j-3)]=t
        yield r
def run():
    rows=list(assemble())
    with dest.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for r in rows:print(r['z'],*[format(float(r[k]),'.8g') for k in ('Fff_exact_eval','FFf_QMC_v2','FFf_stat','S_QMC_v3','S_stat')])
if __name__=='__main__':run()
