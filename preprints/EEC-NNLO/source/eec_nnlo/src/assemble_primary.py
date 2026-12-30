"""Match CF^2 TF nf. No pointwise value assigned to the unresolved real remainder."""
from assemble_secondary import OUT,read,readcsv
import json,csv
import numpy as np
import sympy as sy
def save(name,rows):
    with (OUT/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
def moments():
    d=read('primary_match_moment')
    h=read('primary_h_moment')
    b=read('primary_boundary')
    y=read('primary_more')
    r=read('primary_refine')
    q=read('primary_local')
    v=read('ab_secondary_moments')
    ns=readcsv('nsref_CF2Tnf_cut')
    rows=[]
    sample_r=np.array(r['controlled']['samples'])
    sample_h=np.array([np.array(a['all']['samples'])[:,-1] for a in [h,*h['higher']]]).T
    cov=np.cov(sample_r.T)/len(sample_r)+np.cov(sample_h.T)/len(sample_h)
    for j in range(3):
        hs=[h,*h['higher']][j]['all']
        V=float(sy.sympify(v[j]['subtotal']).evalf(35))
        X=y['exchange'][-1][j]
        a=[d,*y['D']][j]
        D=a['D3']
        F0=b['reference'][j]
        P=hs['mean'][-1]
        B=-10*F0/9
        R=r['controlled']['mean'][j]
        tot=V-2*X+D+P+B+R
        raw=tot-R+r['raw']['mean'][j+3]
        MCerr=np.sqrt(cov[j,j])
        pilot=tot-R+q['all']['mean'][j+3]
        row=dict(j=j,V=V,minus2X=-2*X,D3=D,H_and_SS=P,F0=F0,local=-10*F0/9,integrated_real_residual=R,
            CF2Tnf_estimate=tot,mc_se=MCerr,
            quadrature_change=abs(6-10/9)*abs(b['ref_diff'][j])+abs(a['corrections'][-1]-a['corrections'][-2])+2*abs(y['exchange'][-1][j]-y['exchange'][-2][j]),
            without_control=raw,without_control_se=np.hypot(hs['se'][-1],r['raw']['se'][j+3]),
            pilot=pilot,pilot_real_se=q['all']['se'][j+3])
        for k in (6,7):
            row[f'EERAD_cut{k}']=3*float(ns[j][f'cut{k}_total'])
            row[f'EERAD_cut{k}_err']=3*float(ns[j][f'cut{k}_err'])
        rows.append(row)
        print(j,tot,MCerr,raw,pilot,row['EERAD_cut6'],row['EERAD_cut7'])
    save('EEC_CF2Tnf_moments',rows)
    (OUT/'primary_cov.json').write_text(json.dumps(dict(order='6 z^(j+1) (1-z), j=0,1,2',cov=cov.tolist()),indent=2)+'\n')
def partial():
    v=readcsv('EEC_NNLO_partial_v2')
    h=read('primary_h')['points']
    m=read('primary_match')['points']
    a=read('primary_slice')
    rows=[]
    for i,(r,s) in enumerate(zip(v,h,strict=True)):
        z=r['z'];t=m[z]
        assert float(z)==s['z']==a['z'][i]
        V=float(r['CF2Tnf_secondary']);X=float(r['CF2Tnf_exchange']);SS=float(r['CF2Tnf_primary_SS'])
        est=float(r['CF2Tnf_subtotal'])+float(t['local_match'])+s['finite_PP_PS']
        row=dict(z=z,V=V,minus2X=X,P_SS=SS,P_H_and_1p5B_PP_PS=s['finite_PP_PS'],D3=t['D3'],
                 F0=t['F0'],minus10F0_over9=-10*float(t['F0'])/9,subtotal_before_residual=est,
                 subtotal_se=np.hypot(float(r['primary_SS_se']),s['PS'][0]['se'][1]),
                 subtotal_grid_change=s['PP_grid']+float(r['CF2Tnf_exchange_grid_change']))
        for k in a['decades']:
            key='R_decade_'+str(k['k'])
            row[key]=k['subtracted']['mean'][i]
            row[key+'_se']=k['subtracted']['se'][i]
        row.update(CF2Tnf_point_status='unresolved_low_mass_tail',C_total_status='incomplete')
        rows.append(row)
    save('EEC_CF2Tnf_decomposition',rows)
    print(rows[4])
if __name__=='__main__':moments();partial()
