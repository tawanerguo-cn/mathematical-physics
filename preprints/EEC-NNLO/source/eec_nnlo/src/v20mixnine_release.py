"""Nine-angle FFA assembly. Cache only immutable real and counterterm combinations."""
from v20mixnine import *
from math import hypot
ZCENT=[.25,.5,.75]
def level(z,trial=False):
    if trial:return 15,6,61833,(123 if z<.5 else 27)
    return 16,8,421109,(123 if z<.5 else 59)

def source(z,trial=False):
    n,k,seed,mode=level(z,trial)
    fn=f'v20mixnine_r_{z}_{n}_{seed}_{mode}'
    x=read(fn)
    assert len(x['replicas'])==k
    return x,fn

def samples(src,cv=18):
    a=src['replicas']
    P=array([x['P']for x in a]).sum(1)
    G=array([x['GG']for x in a])
    g=G[:,:4].sum(1)
    g[:,3]+=G[:,4,3]
    c=g[:,3]+cv*g[:,2]
    return P,g,c

def compare(d,a,b,ref):
    p,q,r=samples(a);P,Q,R=samples(b)
    delta=lambda u,v:(v.mean(0)-u.mean(0)).tolist()
    se=lambda u:stats(u)[1]
    diff=float(delta(p[:,4],P[:,4])+delta(r,R))
    err=float(np.linalg.norm([se(y)for y in (p[:,4],P[:,4],r,R)]))
    s=d['diagnostics']
    direct=s['raw_poles']+[d['H5_3g']+s['gg_direct_minus_control']]
    direct_se=s['raw_poles_se']+[float(hypot(se(p[:,4]),se(q[:,3])))]
    S=dict(no_pole_control=direct,no_pole_control_se=direct_se,
           GG_direct_minus_control=s['gg_direct_minus_control'],
           GG_direct_se=s['gg_direct_se'],
           P_reference=ref,P_reference_se=se(P).tolist(),
           P_reference_minus_primary=delta(p,P),
           gg_reference_direct_delta=delta(q,Q),
           gg_reference_control_delta=delta(r,R),
           reference_delta=diff,reference_combined_se=err)
    y=p[:,4]+8*p[:,3]
    S['additional_P_single_control']=dict(
        coefficient=8,delta=8*d['nu_residual'][3],
        no_exchange_se=hypot(se(y),se(r)))
    S['peaks_P']=array([v['P_peaks']for v in a['replicas']]).max(0)[:,4].tolist()
    S['peaks_GG']=array([v['GG_peaks']for v in a['replicas']]).max(0).tolist()
    d['replica_deviations']=dict(P=(p[:,4]-p[:,4].mean()).tolist(),
                                  GG=(r-r.mean()).tolist(),
                                  seeds_P=[x['seed']for x in a['replicas']],
                                  seeds_GG=[x['seed']+1000003 for x in a['replicas']])
    return S

def refresh(z,d):
    key=str(z)
    X=read('v20ninepure_exchange')['points'][key]
    d['H5_exchange']=X['total'][1]
    d['H5']=d['H5_3g']+d['H5_exchange']
    d['sources']['identity']='v20ninepure_'+key+'_'+X['source']
    se=d['scramble_se']
    se['exchange']=X['stderr'][1]
    se['combined']=hypot(se['no_exchange'][-1],se['exchange'])
    ref=read('v20nine_pair')
    h=ref['h4'][key]
    d['H4']=h['H4'][1];d['FFA']=d['H3']+d['H4']+d['H5']
    st=d['stability'];dg=d['diagnostics']
    dg.update(h4_grid=h['best'],h4_last=h.get('last_cell_change_sum'),h4_edge=h['face_change_sum'])
    st['H4_last_cell_changes']=h.get('last_cell_change_sum')[1]if h.get('last_cell_change_sum')else None
    st['H4_last_face_change']=h['face_change_sum'][1]if h['face_change_sum']else None
    st['exchange_last_change']=d['H5_exchange']-X['lower'][1] if X.get('lower')else None
    comp=ref['points'].get(key,{}).get('FFA')
    if comp:
        d['H5_np5b']=dict(value=comp['H5'],scramble_se=comp['scramble_se'],difference=d['H5']-comp['H5'])
    return d

def release(z):
    a,_=source(z)
    b,ref=source(z,True)
    n,h=(28,44)if z==.99 else (24,34)
    d=assemble(z,a,n=n,h=h)
    d['stability']=S=compare(d,a,b,ref)
    S['grid_change']=cmp_grid(z,n)
    # Only OD_independent and negPair_K depend on the three-leg K integral.
    pilot=read('v20mixnine_pilot')['points'][str(z)]
    S['lint_change']=sum(d['counter'][k][-1]-pilot['counter'][k][-1]
                         for k in ['OD_independent','negPair_K'])
    d['sources'].update(H3='v20hard',tri='v20mixtri',weighted='v20mixweighted')
    return refresh(z,d)
def covar(tab):
    out={}
    for name in ['P','GG']:
        vals=array([tab[str(z)]['replica_deviations'][name]for z in ZSET])
        out[name]=(vals@vals.T/(vals.shape[1]*(vals.shape[1]-1))).tolist()
    return dict(order=ZSET,parts=out,warning='Centered scramble covariance estimates for H5_3g only, excluding exchange and grids.')
def exchange_cov():
    X=read('v20ninepure_exchange')['points']
    inputs=[f"v20ninepure_{z}_"+X[str(z)]['source'] for z in ZSET]
    tables=[read(fn)for fn in inputs]
    seeds=tables[0]['seeds']
    if any(t['seeds']!=seeds for t in tables):
        return dict(warning='Mixed seed sets. No joint exchange estimate.')
    y=np.column_stack([array(t['local'])[:,-1,:]for t in tables])
    return dict(order=[[z,c]for z in ZSET for c in ('FFF','FFA','FAA')],
                inputs=inputs,seeds=seeds,matrix=(np.cov(y.T,ddof=1)/len(seeds)).tolist())
def run(zset=ZSET,force=False):
    f=ROOT/'results/v20mixnine.json'
    d=readpath(f)if f.exists()else read('v20mix_three')
    for z in zset:
        key=str(z)
        v=release(z)if force or key not in d['points']else refresh(z,d['points'][key])
        d['points'][key]=v
        print(z,round(v['FFA'],5),round(v['scramble_se']['combined'],5),round(v['stability']['reference_delta'],5),
              'grid',v['stability']['grid_change']['total'],'lint',v['stability']['lint_change'],flush=True)
        d['points']=dict(sorted(d['points'].items(),key=lambda row:float(row[0])))
        if len(d['points'])==9:
            d['side_covariance_H5_3g']=covar(d['points'])
            x=d['side_covariance_exchange']=exchange_cov()
            if 'matrix'in x:
                total=array(x['matrix'])[1::3,1::3]+sum(map(array,d['side_covariance_H5_3g']['parts'].values()))
                d['side_covariance_H5']=dict(order=ZSET,matrix=total.tolist())
        save(f,d)
if __name__=='__main__':
    run([float(x)for x in sys.argv[1:] if x!='--force']or ZSET,'--force'in sys.argv[1:])
