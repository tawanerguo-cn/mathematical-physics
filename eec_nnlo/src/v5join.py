"""Combine identical test functions only. All measurements in dz and Born units."""
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.special import hyp2f1
root=Path(__file__).resolve().parents[1]
R=root/'results'
def read(k):return json.loads((R/('v5'+k+'.json')).read_text())
def csvrows(k):
    with (R/(k+'.csv')).open() as f:return list(csv.DictReader(f))
def raw(k):return [json.loads(l) for l in (root/'data'/('v5'+k+'.jsonl')).read_text().splitlines()]
def save(k,rows):
    with (R/(k+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def meanerr(x):return x.mean(0),x.std(0,ddof=1)/math.sqrt(len(x))
def proj4():
    rq,qp=[{r['seed']:r for r in raw(k)} for k in ['rq_2_18','quad_fixed_2_18']]
    assert len(rq)==30 and rq.keys()==qp.keys()
    for row in [*rq.values(),*qp.values()]:assert row['k']==2 and row['power']==18
    x=np.array([r['mean'] for r in rq.values()])
    y=np.array([np.diff(qp[j]['avg'],axis=0)[0] for j in rq])
    avg,se=meanerr((x+y).reshape(-1,2,12).sum(1))
    return avg,se,dict(replay=sum(t['Nreplay'] for t in qp.values()),avg_change=y.reshape(-1,2,12).sum(1).mean(0).tolist(),
                      covariance_of_mean=(np.cov((x+y).reshape(-1,2,12).sum(1).T)/len(x)).tolist())
def power(v):
    return np.array([v[0],(v[0]+v[1])/2,(v[0]+2*v[1]+v[2])/4])
def moments4():
    g={}
    for r in read('fix'):
        _,n,az,d,j,s,flag=r['task']
        assert r['status']==0 and d==-3 and s==.5 and flag==int(n==30)
        g[n,j]=np.array(r['result'][:2])
    v={n:np.array([g[n,j] for j in range(3)]) for n in [20,22,30]}
    return [power(v[30][:,0]+v[22][:,1]),power(v[22].sum(1)),power(v[20].sum(1))]
def assemble():
    shell=csvrows('v5d5_shell')
    assert all(float(r['cut'])==1e-8 and int(r['nrep'])==42 for r in shell)
    rr={(float(r['z']),float(r['h'])):r for r in shell if r['h']}
    m5={int(r['k']):r for r in shell if r['k']}
    d3,ct,probe=read('d3'),read('d4')['points'],read('probe3')
    v4={r['z']:r for r in csvrows('EEC_NNLO_v4')}
    qa={tuple(row['task'][1:]):row['result'] for row in read('remote')+read('repeat')
         if row['task'][0]=='quad' and row.get('status',0)==0}
    mean,err,meta=proj4()
    pts=[];aux=[]
    for i,key in enumerate(d3):
        z=float(key); k=key[1:]; e=ct[k]
        q=np.array([qa[k,18,0],qa[k,16,1]])-e['CT']
        d4=q[:,-1].sum()
        r=rr[z,1];d5=float(r['D']);se5=float(r['SE'])
        D=probe['h1'][i]+mean[i]+d5
        se=math.hypot(err[i],se5)
        row={name:v4[key][name] for name in ['z','C_total','Fff_exact_eval','FFf_QMC_v2','FFf_stat','S_QMC_v3','S_stat']}
        row.update(D_point='INCOMPLETE',D3_point=d3[key]['n100'],D4_point=d4,D4_high_minus_n12=d4-e['n12']['D4'],
                   h=1,RR_cut=1e-8,D3_probe=probe['h1'][i],D4_probe=mean[i],D4_stat=err[i],D5_probe=d5,D5_stat=se5,
                   D_probe=D,D_stat=se,SU3_nf5_D_probe=40*D,SU3_nf5_D_stat=40*se,
                   D5_cut_change=r['delta_1em7'],D5_cut_change_stat=r['SE_delta_1em7'],
                   D5_h06=float(rr[z,.6]['D']),D5_h14=float(rr[z,1.4]['D']))
        pts.append(row)
        aux.append(dict(z=z,D4_high_minus_CT=q.tolist(),D3_coarsening=probe['h1_coarse'][i]-probe['h1'][i],D3_minus_archive=d3[key]['n100']-d3[key]['archive']))
    vv=[r for r in csvrows('reference_vv_moments') if r['precision']=='r8' and r['n']=='24' and r['end']=='7' and float(r['y0'])==0]
    assert [int(r['k']) for r in vv]==list(range(5))
    f2=csvrows('EEC_CF2Tnf_moments')
    f3=json.loads((R/'audit3_summary.json').read_text())['dual']
    I4,mid,low=moments4()
    moms=[]
    for j in range(3):
        r=m5[j];w=float(vv[j]['D']);a=float(r['D']);s=float(r['SE']);u=w+I4[j]+a
        assert int(f2[j]['j'])==j
        legacy=float(f2[j]['CF2Tnf_estimate'])/3
        f=f3['mean'][j]/3;sf=f3['se'][j]/3
        moms.append(dict(j=j,RR_cut=1e-8,D3=w,D4=I4[j],D4_n22=mid[j],D4_n20=low[j],D4_RQMC=mean[9+j],D4_RQMC_stat=err[9+j],
                         D5=a,D5_stat=s,D5_cut_change=r['delta_1em7'],D5_cut_change_stat=r['SE_delta_1em7'],
                         I_D=u,I_D_stat=s,I_FFf_v3=f,I_FFf_stat=sf,I_FAf_using_v2=4*u-legacy/2,I_FAf=4*u-f/2,I_FAf_stat=math.hypot(4*s,sf/2),
                         SU3_nf5_3I_D=120*u,SU3_nf5_3I_D_stat=120*s))
    free=raw('score_free')
    x=np.array([r['avg'][27:36] for r in free])
    m,s=meanerr(x);y=hyp2f1(3,3,8,np.array(list(d3),float))/504
    return dict(normalization='Born, dz, a=alpha_s(Q)/(2 pi). D stripped by (N-1/N) N nf. Probe width h=1. I_j weight 2 z^(j+1)(1-z).',
                caveats='Uncut D3 and D4. D5 at cut 1e-8. Statistics only, no bound on cut, QMC bias, quadrature, smoothing or source errors. No pointwise D.',
                grid=pts,point_diagnostics=aux,moments=moms,RV_replay=meta,
                free5=dict(theory=y.tolist(),IBP=m.tolist(),stat=s.tolist(),pull=((m-y)/s).tolist(),max_gradient_error=max(r['gnerr'] for r in free)))
if __name__=='__main__':
    d=assemble()
    (R/'v5joined.json').write_text(json.dumps(d,indent=1,allow_nan=False)+'\n')
    save('EEC_NNLO_v5',d['grid']);save('v5moments',d['moments'])
    print('z, D4 fixed, grid change, D4 h=1, se, D5, D h=1, se, cut change')
    for r in d['grid']:print(*(f"{float(r[k]):.6g}" for k in ['z','D4_point','D4_high_minus_n12','D4_probe','D4_stat','D5_probe','D_probe','D_stat','D5_cut_change']))
    print(d['free5']['pull'],d['RV_replay']['replay'],d['RV_replay']['avg_change'])
