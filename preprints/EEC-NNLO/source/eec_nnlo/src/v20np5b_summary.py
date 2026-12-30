"""Assemble the independently matched half-angle FAA coefficient and audit precision."""
from v20np5b import np,root,point,folder,integrand
from v20np5 import read
from v20np5b_run import sample
from scipy.stats import qmc
import json
def stats(v):
    a=np.array(v);std=a.std(0,ddof=1)
    return dict(mean=a.mean(0).tolist(),sd=std.tolist(),se=(std/np.sqrt(len(a))).tolist())
def aggregate():
    tri=read('v20np5b_tri')['rows'][-1]['half'][1]
    out=dict(columns=['B_direct','B_taper_no_input','B_taper','B_direct_split_tri','pair_change',
                       'triple_change','pair_null','triple_null','pair_pole','2tri_pole','2J0'])
    for field in ['mean','prefix']:
        rows={}
        for key in ['test','cross']:
            data=read('v20np5b_'+key)
            v=np.array([r[field] for r in data['replicas']])
            d=v[:,[9,11,10]]-v[:,4:6].sum(1)[:,None]
            rows[key]=np.c_[d,d[:,0]-v[:,3]+v[:,5]+tri,v[:,2:4]-v[:,4:6],v[:,4:9]]
        rows['all']=np.vstack(list(rows.values()))
        out[field]={k:stats(v) for k,v in rows.items()}
    return out
def audit():
    ans=[]
    for key in ['test','cross']:
        for r in read('v20np5b_'+key)['replicas']:
            n=1<<r['bits']
            path=folder/f"run_{r['seed']}_{r['profile']}.npz"
            if path.exists():
                arc=np.load(path);x,y,v,u=[arc[k] for k in ('x','y','v','u')]
            else:
                u=qmc.Sobol(8,seed=r['seed'],scramble=True,bits=48).random_base2(r['bits'])
                v,x,y=sample(u,r['orientation'],r['powers'],r['spread'],r['mode'],r['spin'],r['tol'],profile=r['profile'])
            direct=v[:,9]-v[:,4]-v[:,5]
            risk=x[:,-1]*y[:,14]
            j=np.unique(np.r_[np.argsort(abs(direct))[-4:],np.argsort(risk)[-2:]])
            check,est=integrand(.5,u[j],orientation=r['orientation'],mode=r['mode'],spin=r['spin'],
                                tol=1.e-5,powers=r['powers'],spread=r['spread'],profile=r['profile'])
            ans.append(dict(seed=r['seed'],mode=r['mode'],checked=j.tolist(),mean_est=r['mean_error'],
                            mean_est_strict_selected=est.sum()/n,peak=float(max(abs(direct))/n),
                            difference=float(abs(check-direct[j]).sum()/n),mean=float(direct.mean())))
    return dict(rows=ans,checked=sum(len(t['checked']) for t in ans),
                max_mean_est=max(t['mean_est'] for t in ans),max_difference=max(t['difference'] for t in ans),
                max_single_point=max(t['peak'] for t in ans))
def half(a=None):
    if a is None:a=aggregate()
    h3=read('v20hard')['points']['0.5']
    h4=read('v20virt_psummary')
    assert h4['colors'][2]=='FAA'
    q=read('v20np5_test')['full'];p=read('v20np5_alternate')['full']
    h=float(h3['total'][2]);w=h4['H4'][2]
    B=a['mean']['all']['mean'][0];s=a['mean']['all']['se'][0]
    R=q['H5_minus_B']['mean'][2];e=q['H5_minus_B']['se'][2]
    return dict(scope='CF CA^2, Born-normalized coefficient of a_s^3 dz, z=0.5. No endpoint distributions.',
                H3=h,H4=w,H4_last_cell_change=h4['grid']['sum_cell_changes'][-1][2],
                H4_max_cell_change=h4['grid']['max_sum_cell_changes'][2],
                H4_last_face_change=h4['face_grid']['sum_cell_changes'][-1][2],
                Qpair=q['controlled']['mean'][2],Qpair_se=e,shift=q['shift'][2],
                H5_minus_B=R,H5_minus_B_alternate=p['H5_minus_B']['mean'][2],
                B=B,B_se=s,H5=R+B,total=h+w+R+B,scramble_se=np.hypot(s,e),
                alternatives=[h+w+R+x for x in a['mean']['all']['mean'][:4]],
                warning='Empirical scramble errors exclude external inputs, precision, rare events and truncation.')
if __name__=='__main__':
    a=aggregate();d=dict(half=half(a),B=a,precision=audit())
    (root/'results/v20np5b_summary.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print(d['half']);print({k:v for k,v in d['precision'].items() if k!='rows'})
