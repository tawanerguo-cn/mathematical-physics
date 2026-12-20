"""Six-angle direct Qpair and B evaluations for FFA, FAA. No external fit."""
from v20ninepair_base import *
if __name__=='__main__':single()
from v20np5b_colors import sample,settings,columns
from v20np5b_qpair import points as qpoints,DEFAULT as Q0,ALT as Q1
from v20np5b_tri import hard
from v20np5 import reference,read as file
from scipy.stats import qmc
from functools import lru_cache
import numpy as np
from mpmath import mp
from v20rfseven_guard import usage
from lo import stripped

TAGS=('main','other')
CTRL=np.array([21.,14.5])
@lru_cache(None)
def refs(z):
    a=file('v20angtri_assemble')['points'][f'{z:.2f}']
    q,shift=reference(z)
    with mp.workdps(45):A=float(stripped(str(z)))
    assert abs(hard(z,240)-A)<1e-10*(1+abs(A))
    b=np.array([[q[c,0],2*a['triple'][c][0],q[c,1]-A*(11/2 if c==1 else 0)]for c in (1,2)])
    poly=[]
    for c in (1,2):
        rows=file('v20np5b_tri_ffa'if c==1 else'v20np5b_tri')['rows']
        poly.append([float(v['constant'][1]*A*(3-c))for v in rows])
    return dict(B=b.tolist(),Q=q[1:].tolist(),shift=shift[1:].tolist(),pole_order=['pair_pole','2tri_pole','corner'],
             hard=A,triangle=poly,H3=list(map(float,file('v20hard')['points'][str(z)]['total'][1:3])))
def record(v):
    n=len(v);a=v[:n//2];r=v[:,0]
    j=int(np.argmax(abs(r)))
    return dict(mean=v.mean(0).tolist(),prefix=a.mean(0).tolist(),peak=j,peak_value=float(r[j]/n),
                abs_mean=float(abs(r).mean()),rms=float(r.std()),
                top4_abs=float(np.partition(abs(r),n-4)[-4:].sum()/n))
def sobol(d,seed,bits):
    return qmc.Sobol(d,scramble=True,seed=seed,bits=48).random_base2(bits)
def pair(z,tag,bits,seed,ori,dual=False):
    u=sobol(5,seed,bits);n=len(u);qref=np.array(refs(z)['Q'])
    pars=Q0 if tag=='main'else Q1
    jac=np.ones(len(u))
    if dual:
        from v20ninepair_map import qwarp
        u,jac=qwarp(u,z,pars[2])
    y=qpoints(z,u,ori,pars=pars)[:,1:]*jac[:,None,None]
    def control(y):return y[:,:,1]+CTRL*(y[:,:,0]-qref[:,0])
    combined=control(y)
    js=np.unique(np.r_[np.argsort(abs(combined),axis=0)[-6:].ravel(),np.argsort(np.minimum(u,1-u),axis=0)[:3].ravel()])
    t=qpoints(z,u[js],ori,wide=True,pars=pars)[:,1:]*jac[js,None,None]
    diff=abs(control(t)-combined[js]).sum(0)/n
    y[js]=t
    v=control(y)
    assert np.isfinite(v).all()
    return dict(seed=seed,ori=ori,strict_points=len(js),strict_change=diff.tolist(),
                values={COLORS[i+1]:record(np.c_[v[:,i],y[:,i]])for i in (0,1)})
def smooth(x,y,v):
    """A zero-log-integral polynomial cutoff across the radial step."""
    t,u=x[:,8:10].T
    _,b,c,d=y[:,:12].reshape(-1,4,3).sum(2).T
    def diff(t):
        r=t/2;l=2*np.log(2.)-1.
        return r*(l+(1-l)*r)-(t>=1)
    p=diff(t);q=diff(u)
    return v[:,0]+x[:,-1]*(p*(c-(u<1)*d)+q*(b-(t<1)*d)+p*q*d)
def bulk(z,c,tag,bits,seed,ori,dual=False,cluster=0.):
    mode,pars=settings[tag];u=sobol(8,seed,bits);n=len(u)
    ref=np.array(refs(z)['B'][c-1])
    if dual:
        from v20ninepair_map import sample as f,scales
        args=(scales(z,tag),cluster)
    else:f=sample;args=()
    v,x,y=f(u,z,c,mode,pars,ori,3,.05,ref,*args)
    J=x[:,-1];d=J*y[:,14]
    sv=smooth(x,y,v)
    js=np.unique(np.r_[np.argsort(abs(v[:,0]))[-6:],np.argsort(d)[-3:],np.argsort(J*y[:,13])[-3:],
                       np.argsort(abs(sv))[-4:]])
    tight,xx,yy=f(u[js],z,c,mode,pars,ori,3,1.e-5,ref,*args)
    diff=abs(tight[:,0]-v[js,0]).sum()/n
    news=smooth(xx,yy,tight)
    sdiff=abs(news-sv[js]).sum()/n
    sv[js]=news
    v[js]=tight;y[js]=yy
    if not np.isfinite(v).all():raise ArithmeticError('nonfinite B')
    a=record(v);a.update(seed=seed,ori=ori,strict_points=len(js),strict_change=float(diff),
               smooth=record(sv[:,None]),smooth_strict_change=float(sdiff),
               error_estimate=float((J*y[:,13]).mean()),recovery=y[:,15:17].sum(0).tolist(),
               peak_u=u[a['peak']].tolist(),peak_geometry=x[a['peak']].tolist())
    return a
def stats(v):
    a=np.array(v);k=len(a)
    return dict(mean=a.mean(0).tolist(),se=(a.std(0,ddof=1)/np.sqrt(k)).tolist()if k>=2 else None)
def collect(run,c):
    out={}
    name=COLORS[c]
    for label,kind in [('Q','Qpair'),(name,'B')]:
        if label not in run:return
        a=run[label]
        merged=[]
        by={}
        strict=[]
        for tag in TAGS:
            if not a.get(tag):return
            seq=a[tag]
            rows=[r['values'][name]for r in seq]if label=='Q'else seq
            strict.extend([r['strict_change'][c-1]if label=='Q'else r['strict_change']for r in seq])
            by[tag]=stats([w['mean']for w in rows])
            merged+=rows
        if len(a['main'])!=len(a['other'])or len(a['main'])<2:return
        peaks=np.array([w['peak_value']for w in merged])
        top=int(np.argmax(abs(peaks)))
        reps=np.array([w['mean'][0]for w in merged]).reshape(2,-1)
        h=reps.shape[1]//2
        batches=[float(reps[:,:h].mean()),float(reps[:,h:].mean())]
        leave_one=(reps.size*reps.mean()-reps)/(reps.size-1)
        out[kind]=dict(by,replicas=len(merged),all=stats([w['mean']for w in merged]),
               prefix=stats([w['prefix']for w in merged]),
               profile_gap=by['main']['mean'][0]-by['other']['mean'][0],
               batches=batches,double_batch_gap=batches[0]-batches[1],
               leave_one_replica_range=[float(leave_one.min()),float(leave_one.max())],
               max_point_full_mean=float(peaks[top]/len(merged)),
               max_point_per_replica=float(abs(peaks[top])),strict_abs_per_replica=max(strict),
               strict_abs_total=float(np.mean(strict)),worst_replica=top,
               top4_abs_total=float(np.mean([w['top4_abs']for w in merged])))
        if kind=='B'and all('smooth'in w for w in merged):
            out[kind]['smooth']=dict(stats([w['smooth']['mean'][0]for w in merged]),
                strict_abs_total=float(np.mean([w['smooth_strict_change']for w in merged])),
                max_point_abs=max(abs(w['smooth']['peak_value'])for w in merged)/len(merged))
    return out
def summary(d,z):
    key=angle(z)
    t=d['runs'][key];r=refs(z)
    if 'H4'not in d['h4'].get(key,{}):return
    four=d['h4'][key]
    sizes=[len(t.get(label,{}).get(tag,()))for label in ('Q','FFA','FAA')for tag in TAGS]
    if len(set(sizes))!=1 or sizes[0]<2:return
    rows={}
    cfg=t['config']
    for c in (1,2):
        pair=collect(t,c)
        if pair is None:continue
        a=pair['Qpair'];b=pair['B']
        h3=r['H3'][c-1];h4=four['H4'][c];shift=r['shift'][c-1]
        A=a['all']['mean'];B=b['all']['mean']
        h5=A[0]+B[0]+shift
        total=h3+h4+h5
        alt={tag:h3+h4+shift+a[tag]['mean'][0]+b[tag]['mean'][0]for tag in TAGS}
        qres=(np.array(A)[[1,3,4]]-r['Q'][c-1]).tolist()
        bres=(np.array(B)[7:10]-r['B'][c-1]).tolist()
        batches=[h3+h4+shift+u+v for u,v in zip(a['batches'],b['batches'])]
        result=dict(z=z,color=COLORS[c],H3=h3,H4=h4,Qpair=A[0],shift=shift,B=B[0],H5=h5,total=total,
          scramble_se=float(np.hypot(a['all']['se'][0],b['all']['se'][0])),
          profiles=alt,profile_gap=alt['main']-alt['other'],
          batches=batches,double_batch_gap=batches[0]-batches[1],
          prefix=h3+h4+shift+a['prefix']['mean'][0]+b['prefix']['mean'][0],
          qbits=cfg['qbits'],bbits=cfg.get('faa_bits',cfg['bbits'])if c==2 else cfg['bbits'],map_name=cfg.get('map_name','original'),
          Q_residual=qres,B_residual=bres,
          Q_residual_se=[a['all']['se'][j]for j in (1,3,4)],B_residual_se=b['all']['se'][7:10],
          B_taper_without_reference=total+B[1]-B[0],B_taper_with_reference=total+B[2]-B[0],
          triangle_crosscheck=total+r['triangle'][c-1][-1]-B[4],
          H4_grid=four['best'],H4_cell_change=four.get('last_cell_change_sum',[None]*6)[c],diagnostics=pair)
        if 'smooth'in b:result['smooth_total']=total+b['smooth']['mean']-B[0]
        rows[COLORS[c]]=result
    if 'FFA'in rows and 'FAA'in rows:
        q=np.array([[rec['values'][c]['mean'][0]for c in ('FFA','FAA')]for tag in TAGS for rec in t['Q'][tag]])
        cov=float(np.cov(q.T)[0,1]/len(q))
        W=np.array([16/3,12.]);both=[rows[k]for k in ('FFA','FAA')]
        rows['weighted']=dict(total=float(W@[o['total']for o in both]),qpair_mean_cov=cov,
              scramble_se=float(np.sqrt((W*W)@[o['scramble_se']**2 for o in both]+2*W.prod()*cov)),
              profiles={tag:float(W@[o['profiles'][tag]for o in both])for tag in TAGS})
        d['points'][key]=rows
def run(z,qbits=13,bbits=10,count=4,dual=False,refine=False,faa_bits=None,cluster=False):
    key=angle(z);d=read()
    if faa_bits is None:faa_bits=bbits
    if faa_bits<bbits:raise ValueError('FAA bit count')
    if cluster and not dual:raise ValueError('--cluster requires --dual')
    if min(qbits,bbits)<5 or count<2:raise ValueError('must have complete profiles and prefix')
    t=d['runs'].setdefault(key,{})
    cfg=dict(z=z,qbits=qbits,bbits=bbits,control=CTRL.tolist(),B_columns=columns,
          Q_columns=['Qpair','pair_pole','Q_raw','2J0','2J1'],refs=refs(z),Q_profiles=[Q0,Q1],B_profiles=settings)
    if dual:
        from v20ninepair_map import scales
        cfg.update(map_name='two_end',energy_powers=[scales(z,k) for k in TAGS],q_share=True)
    if faa_bits!=bbits:cfg['faa_bits']=faa_bits
    if cluster:cfg['cluster_ffa']=[.35,.25]
    cfg=json.loads(json.dumps(cfg))
    old=t.setdefault('config',cfg)
    if old!=cfg:
        sizes=[len(t.get(label,{}).get(tag,()))for label in ('Q','FFA','FAA')for tag in TAGS]
        fbits=old.get('faa_bits',old['bbits'])
        if not refine or min(sizes)<2 or len(set(sizes))!=1 or old['bbits']>bbits or fbits>faa_bits or old['qbits']>qbits:
            raise ValueError('different or incomplete batch. Use --refine only after a completed lower stage.')
        if count<sizes[0]:raise ValueError('retain replica count')
        for name in ('control','B_columns','Q_columns','Q_profiles','B_profiles','refs'):
            if cfg[name]!=old[name]:raise ValueError('physics inputs changed')
        summary(d,z)
        old_id=f"{old.get('map_name','original')}_{old['bbits']}_{fbits}_{old['qbits']}"+('_cluster'if old.get('cluster_ffa')else'')
        hist=d.setdefault('lower_stages',{}).setdefault(key,{})
        if old_id in hist:raise ValueError('overwriting archived batch')
        hist[old_id]=dict(run=t,points=d['points'].get(key))
        prior=t
        t=d['runs'][key]=dict(config=cfg)
        if old['qbits']==qbits and old.get('q_share')==cfg.get('q_share'):t['Q']=json.loads(json.dumps(prior['Q']))
        if old.get('map_name')==cfg.get('map_name')and old.get('energy_powers')==cfg.get('energy_powers'):
            if old['bbits']==bbits and old.get('cluster_ffa')==cfg.get('cluster_ffa'):t['FFA']=json.loads(json.dumps(prior['FFA']))
            if fbits==faa_bits:t['FAA']=json.loads(json.dumps(prior['FAA']))
        save(d)
    start=time.perf_counter()
    for i in range(count):
        for c in (0,1,2):
            label=('Q','FFA','FAA')[c]
            for k,tag in enumerate(TAGS):
                g=t.setdefault(label,{}).setdefault(tag,[])
                seed=24193051+10000000*SIDES.index(z)+2000000*c+900001*k+2017*i
                if len(g)>i:
                    assert g[i]['seed']==seed
                    continue
                if c:r=bulk(z,c,tag,bbits if c==1 else faa_bits,seed,i%2,dual,
                            cfg['cluster_ffa'][k]if cluster and c==1 else 0.)
                else:r=pair(z,tag,qbits,seed,i%2,dual)
                g.append(r)
                if not c:val=[r['values'][j]['mean'][0]for j in ('FFA','FAA')]
                else:val=[r['mean'][0],r['peak_value']]
                print(z,i,label,tag,np.round(val,3),'s',round(time.perf_counter()-start,2),flush=True)
                save(d)
        if i>=1 and (key not in d.get('lower_stages',{}) or i+1==count):
            summary(d,z)
            save(d)
    summary(d,z);save(d)
    if key in d['points']:
        for k,r in d['points'][key].items():print(z,k,'total,SE',round(r['total'],4),round(r['scramble_se'],4),'profiles',r['profiles'],flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('z',nargs='+',type=float)
    p.add_argument('--qbits',default=13,type=int);p.add_argument('--bbits',default=10,type=int)
    p.add_argument('--count',type=int,default=4)
    p.add_argument('--faa-bits',type=int,help='increase FAA statistics separately')
    p.add_argument('--dual',action='store_true',help='use two-ended log-energy map')
    p.add_argument('--cluster',action='store_true',help='resolve FFA radii at large spectator energies')
    p.add_argument('--refine',action='store_true',help='archive completed lower stage and run a larger stage')
    a=p.parse_args()
    for z in a.z:run(z,a.qbits,a.bbits,a.count,a.dual,a.refine,a.faa_bits,a.cluster)
