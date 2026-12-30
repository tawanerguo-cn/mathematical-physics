"""Assemble uncut C_ant, compare windows to finite Legendre projection, and audit historical C."""
from v6c import *
from v6c_dual import density,direct,total,mp
import csv,gzip
Z=np.array([.01,.05,.1,.25,.5,.75,.9,.95,.99])
LOG=ROOT/'data/v6c.json.gz'
OUT=ROOT/'results'
RUNS={'RV':'4_36600_15','RR':'5_36700_17','RV0':'4_36040_15','RR0':'5_36050_17','G4':'gap4','G5':'gap5','RV2':'14_37700_15'}
def from_run():
    raw={}
    for name,stem in RUNS.items():
        vals=[]
        for x in (WORK/(stem+'.jsonl')).read_text().splitlines():
            q=json.loads(x)
            q.pop('seconds',None)
            vals.append(q)
        raw[name]=vals
    raw['VV']={str(n):np.loadtxt(WORK/f'vv6_{n}.txt').tolist() for n in (36,54,72,96)}
    return raw
def archive():
    raw=from_run()
    assert [len(raw[n]) for n in RUNS]==[16,20,24,32,12,20,12]
    LOG.write_bytes(gzip.compress(json.dumps(raw,allow_nan=False,separators=(',',':')).encode(),mtime=0))
def read():return json.loads(gzip.decompress(LOG.read_bytes()))
def spectrum(N=64,order=17):
    from scipy.special import roots_legendre, expit
    import sympy as sp
    tab=json.loads((OUT/'endpoints.json').read_text())['exact']['3']
    def lp(name):
        return np.array([float(sp.sympify(x).expand().coeff(sp.Symbol('CF'),3))/8 for x in tab[name]])
    u,w=roots_legendre(N)
    t=(np.arange(-62,63,4)[:,None]+2*u).ravel()
    dt=np.tile(w*2,32)
    z,zb=expit(t),expit(-t)
    W=testfn(z[:,None],Z[None,:],zb[:,None])
    P=np.polynomial.legendre.legvander(z-zb,order-1)
    B=np.polynomial.polynomial.polyval
    Y=2*zb*B(-np.logaddexp(0,-t),lp('small')) + 2*z*B(-np.logaddexp(0,t),lp('back'))
    dz=dt*z*zb
    return (W.T*dz)@P*(2*np.arange(order)+1),P.T@(dz*Y),W.T@(dz*Y)
def st(v):return np.std(v,axis=0,ddof=1)/len(v)**.5
def tab(v):return [np.mean(v,0).tolist(),st(v).tolist()]

def report(raw,write=False):
    def arr(key,field='mean'):return np.array([x[field] for x in raw[key]])
    vv=np.array(raw['VV']['96'])
    rv,rr=arr('RV'),arr('RR')
    mean=vv+rv.mean(0)+rr.mean(0)
    se=np.hypot(st(rv),st(rr))
    rows=[]
    for i,z in zip([*range(17,26),0],[*Z,'I0']):
        row=[z,1 if i else '',mean[i],se[i],vv[i],rv.mean(0)[i],rr.mean(0)[i],st(rv)[i],st(rr)[i]]
        rows.append(row)
    if write:
        with (OUT/'v6c.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['z','h','C_ant','SE','VV','RV','RR','RV_SE','RR_SE'])
            w.writerows(rows)
    res=dict(units='C_ant=FFF/8, Born, a=alpha_s/(2pi), h=1 logit signed windows, no invariant cuts',z=Z.tolist(),
             coefficients=mean[:17].tolist(),se=se[:17].tolist(),direct=mean[17:26].tolist(),direct_se=se[17:26].tolist(),
             vv_72_to_96=np.max(abs(np.array(raw['VV']['72'])-vv)),aux={},projections={})
    full,lp_leg,lp_direct=spectrum()
    comp,_,_=spectrum(44)
    res['lp']={'legendre':lp_leg.tolist(),'direct':lp_direct.tolist()}
    for n in (5,9,13,17):
        p=full[:,:n]
        def diff(q):return q[:,:n]@p.T-q[:,17:26]
        a=diff(rv);b=diff(rr)
        res['projections'][str(n)]=dict(value=(p@mean[:n]).tolist(),excess=(p@mean[:n]-mean[17:26]).tolist(),
                            paired_se=np.hypot(st(a),st(b)).tolist(),kernel_quad_error=np.max(abs(p-comp[:,:n])),
                            excess_lp=(p@(mean[:n]-lp_leg[:n])+lp_direct-mean[17:26]).tolist())
    for key in ('RV','RR','RV0','RR0','RV2'):
        x=arr(key)
        res['aux'][key]=dict(I0=tab(x[:,0]),edge_cut=tab(arr(key,'cut')),legendre=tab(x[:,:17]),
              rawI0=tab(arr(key,'raw')),volume=tab(arr(key,'volume')),minedge=arr(key,'minedge').min(),
              replay=int(arr(key,'replay').sum()),bad_before=int(arr(key,'bad').sum()),
              max_unweighted_quad_discrepancy=arr(key,'audit').max(),
              worst_single_event=(arr(key,'peak').max(0)/len(x)).tolist())
    # Keep the historical reweighting orthogonal to the h=1 estimates.
    old=json.loads((OUT/'v5c_summary.json').read_text())
    rec,=[q for q in old['scan'] if q['cut']==1e-6]
    dv=vv[-2]-old['vv']
    g4=arr('G4').sum(1);g5=arr('G5').sum(1)
    old_model=(rec['rv_original_reconstructed']['value']+rec['rr']['value']+vv[-2]+g4.mean()+g5.mean())*8/9
    ms=(rec['rv_original_reconstructed']['se']**2+rec['rr']['se']**2+st(g4)**2+st(g5)**2)**.5*8/9
    res['legacy']=dict(delta=1e-6,C_floor=1e-5,table1=[3.31,0.03],paper_fractional_systematic=.06,
        fixed_no_floor=rec['SU3_Cpar'],tree_su3=rec['tree_shift']*8/9,loop_su3=rec['extra_loop_shift']['value']*8/9,
        floor_VV=dv,floor_RV=tab(g4),floor_RR=tab(g5),floor_RR_split=tab(arr('G5')),floor_su3=(dv+g4.mean()+g5.mean())*8/9,
        old_model_su3=[old_model,ms],residual_to_table1=3.31-old_model,
        hard_below_floor=int(arr('G4','hard_below_floor').sum()+arr('G5','hard_below_floor').sum()),
        counts=[int(arr(k,'accepted').sum()) for k in ('G4','G5')])
    if write:
        mp.dps=40
        D=[density(str(r)) for r in Z]
        ref=[direct(mp.mpf(str(r))) for r in Z]
        du=json.loads((OUT/'v5c_dual.json').read_text())
        shift=np.array([q['shift'] for q in du['replicates']])
        res['dual']=dict(J=str(total()),log2_I0=str(3*total()/16),density_J=[str(x) for x in D],
                max_direct_error=float(max(abs(x-y) for x,y in zip(D,ref))),decade_d2=float(3*total()/8*mp.log(10)**2),
                v5_second_differences=tab(np.diff(shift,n=2,axis=1)))
        (OUT/'v6c.json').write_text(json.dumps(res,allow_nan=False,indent=1)+'\n')
    return rows,res
if __name__=='__main__':
    if '--archive' in sys.argv:archive()
    raw=from_run() if '--preview' in sys.argv else read()
    rows,res=report(raw,True)
    print(*rows,res['legacy'],res['dual'],sep='\n')
