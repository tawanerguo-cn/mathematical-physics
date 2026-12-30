"""Finite checks: C++ generated kernels, local recoil angles, chart Jacobians."""
from v20sing import *
import singlet_rv as rv
import singlet_box_mc as box
import singlet_fixed as old
from scipy.special import hyp2f1
def check_events():
    allrows=[]
    for z in [.01,.37,.5,.99]:
        v=.1+.8*qmc.Sobol(4,seed=567).random_base2(6)
        v[:,2]=(np.arange(64)%8+.2+.6*(v[:,2]*8%1))/8
        p,j=four(v,z)
        n=p[:,:,1:]/p[:,:,:1]
        x,y,P,J=energies(v,z)
        def dot(a,b):return (a*b*np.array([1,-1,-1,-1])).sum(axis=-1)
        e=float(np.max(abs(p.sum(1)-np.array([1.,0,0,0]))))
        e=max(e,float(np.max(abs(np.linalg.norm(n,axis=-1)-1))))
        e=max(e,float(np.max(abs(2*dot(p[:,0],p[:,1])/(x*y)-z))))
        e=max(e,float(np.max(abs(2*dot(p[:,2],p[:,3])-P))))
        assert e<1e-10
        # Work in the P frame using an independent direct Lorentz transform.
        K=p[:,2]+p[:,3];M=np.sqrt(P)
        boost=lambda q:old.boost(q,K*old.sign,M)
        def axis(c):
            h=boost(p[:,c])
            return h[:,1:]/h[:,:1]
        A,B,C=map(axis,[0,1,2])
        Z=np.sum((A-B)**2,axis=1)/4
        assert np.max(abs(Z-z*P/(1-z+z*P)))<1e-10
        centers=np.stack([A,B,-A,-B],axis=1)
        assert np.all(np.argmin(np.linalg.norm(C[:,None]-centers,axis=-1),axis=1)==(v[:,2]*4).astype(int))
        # Uncompiled spinor formulas. All 7 kernels are compared separately.
        f,g=rv.sym(p),rv.sym(p[:,[0,2,1,3]])
        ref=np.column_stack([box.batch(p),4*box.batch(p[:,[0,2,1,3]]),box.batch(p[:,[2,3,0,1]]),
            2*f['F'],4*g['F'],2*(f['RV4D']-f['F']+old.integrated(p,K)),
            4*(g['RV4D']-g['F']+old.integrated(p[:,[0,2,1,3]],K))])
        a,b=cut4(p),cut4(p,False)
        delta=lambda q,t:np.max(j[:,None]*abs(q-t),axis=0)
        err=delta(ref,b);fast=delta(a,b)
        print(z,e,err,fast,flush=True)
        assert np.all(err<1e-5) and np.all(fast<1e-5)
        allrows.append(dict(z=z,momenta=e,cpp_vs_numpy=err.tolist(),double_vs_long_double=fast.tolist()))
    return allrows
def collect():
    def get(tag):return json.loads((R/('v20sing_'+tag+'.json')).read_text(encoding='utf-8'))
    main=get('all')['points'];high=get('rr_high')['points'];grid=get('quad')['values']
    series=get('series')['points']
    prev={a['z']:a for a in csv.DictReader((R/'singlet3_angles.csv').open(encoding='utf-8'))}
    out={}
    for z,q in main.items():
        g=[row for row in grid if row['z']==float(z)]
        v=q['vv'];r=high[z]['five'];b=q['four']
        s=math.fsum([r['total'],b['total'],*v.values()])
        sigma=math.hypot(r['se'],b['se'])
        u=series[z]['levels'][-1]
        item=dict(z=z,ggg=v['ggg'],qqg=v['qqg'],four=b['total'],four_se=b['se'],five=r['total'],five_se=r['se'],
             S=s,se=sigma,SU3_nf5=s*40/99,SU3_nf5_se=sigma*40/99,
             four_gauss12=g[-1]['total'],gauss12_minus10=g[-1]['total']-g[-2]['total'],
             series3=u['S'],series3_minus_stat=u['S']-s)
        if z in prev:
            row=prev[z]
            item['v3_S']=float(row['S']);item['v3_SE']=float(row['SE'])
            item['v3_pull']=(s-float(row['S']))/math.hypot(sigma,float(row['SE']))
            item['gg_error']=g[-1]['sums'][2]-float(row['box_gg'])
            assert abs(item['v3_pull'])<5
        for tag,vv,phase in [('four',b,hyp2f1(3,3,7,float(z))/360),
                             ('five',r,hyp2f1(3,3,8,float(z))/322560)]:
            item[tag+'_phase_pull']=(vv['mean'][-1]-phase)/vv['stderr'][-1]
            assert abs(item[tag+'_phase_pull'])<5
        assert [x['k'] for x in series[z]['levels']]==[1,2,3]
        item['series3_capped']=sum(u[k]['capped'] for k in ['four','five'])
        item['series3_raw']=sum(v.values())+sum(sum(u[k]['unmodified'][:-1]) for k in ['four','five'])
        out[z]=item
    return out
if __name__=='__main__':
    data={'events':check_events(),'summary':collect(),
          'scope':'Statistical S uses 8 x 4096 four-body and 12 x 262144 five-body points. Three-body series from v19. No truncation constant inferred from grid shifts.'}
    print(data['summary'])
    (R/'v20sing_check.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf-8')

