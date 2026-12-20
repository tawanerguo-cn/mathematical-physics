"""Pointwise subtotals for disjoint contributions at mu=Q. No total NNLO value."""
import json,csv
import mpmath as mp
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
def readcsv(key):
    with (OUT/(key+'.csv')).open() as f:return list(csv.DictReader(f))
def read(key):return json.loads((OUT/(key+'.json')).read_text())
def run():
    mp.mp.dps=38
    v=readcsv('EEC_Abelian_secondary')
    x=read('exch')['runs']['n52_p5']
    p=read('primary_ss')['entries']
    alt=read('primary_ss_reduce')['raw']
    XMC=readcsv('nsref_exchange')
    rows=[]
    for q,w,m,b in zip(v,p,alt,XMC,strict=True):
        z=q['z']
        assert float(z)==w['z']==m['z']==float(b['z'])
        k=x[z]
        a=mp.mpf(q['subtotal'])
        y=mp.mpf(k['C'])
        de=mp.mpf(k['C_abs_change'])
        t=w['mean'][-1];err=w['se'][-1]
        u=a-2*y+t
        r=dict(z=z,CF2Tnf_secondary=q['subtotal'],CF2Tnf_exchange=-2*y,
               CF2Tnf_exchange_grid_change=2*de,CF2Tnf_exchange_RQMC=b['with_exact_constant'],
               CF2Tnf_exchange_RQMC_err=b['with_exact_constant_err'],
               exchange_pull=(float(b['with_exact_constant'])+2*float(y))/float(b['with_exact_constant_err']),
               CF2Tnf_primary_SS=t,primary_SS_se=err,primary_SS_reduced=m['mean'][-1],
               primary_SS_reduced_se=m['se'][-1],primary_SS_pull=m['pull'],
               CF2Tnf_subtotal=u,CF2Tnf_subtotal_mc_se=err,CFCATnf_exchange=y,CFCATnf_exchange_grid_change=de,
               SU3_nf5_subtotal=mp.mpf(40)/9*u+10*y,SU3_nf5_subtotal_mc_se=40/9*err,
               C_total_status='incomplete')
        rows.append({k:mp.nstr(a,15) if isinstance(a,mp.mpf) else a for k,a in r.items()})
    with (OUT/'EEC_NNLO_partial_v2.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print('exchange independent pulls',max(abs(r['exchange_pull']) for r in rows))
    print('primary independent grid pulls',max(abs(r['primary_SS_pull']) for r in rows))
    assert max(abs(r['exchange_pull']) for r in rows)<4
    print(rows[4])
if __name__=='__main__':run()
