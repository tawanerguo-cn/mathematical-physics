"""Mixed-cut NNLO diagnostic. Never return a C(z) point from a signed window."""
import numpy as np,json,math
from v6join import R,get,put,evaluate as old,inputs,weights,colors,contract,keys
from functools import lru_cache
def read(name):return json.loads((R/(name+'.json')).read_text())
@lru_cache(None)
def tables():
    ax=read('v7a_windows');rv=read('v7rv');labels=ax['labels']
    assert all(i==('window_'+j if j!='I0' else j) for i,j in zip(rv['columns'][:10],labels,strict=True))
    d,a=np.array([[z['d'][:10],z['a'][:10]] for z in rv['replicas']]).transpose(1,0,2)
    b=np.hstack([(2*d-a)/8,-a/4])
    mean=b.mean(0)
    cov=np.cov(b.T)/len(b)
    rows={keys(r['obs']):r for r in get('v7a_windows')}
    cab=np.array(ax['cov_A_B'])
    assert np.min(np.linalg.eigvalsh(cab+cov))>-1e-8
    return [keys(u) for u in labels],rows,mean,cov,cab,inputs()
def evaluate(*,obs,N=3,nf=5,charges=(2,-1,-1,2,-1)):
    labels,add,v,cov,cab,inp=tables()
    if obs not in labels:raise ValueError('Window unavailable. No continuous C(z) yet.')
    i=labels.index(obs);q=add[obs]
    r=old(obs=obs,N=N,nf=nf,charges=charges,tables=inp)
    w=weights(N,nf,charges)
    names=('A','B','C_ant','D','FFf','Fff','S')
    x=np.asarray([r[a] for a in names]);idx=np.ix_([i,i+10],[i,i+10]);dv=v[[i,i+10]]
    x[:2]+=dv
    delta=float(q['delta_A5']);de=float(q['delta_A5_se'])
    sh=next(a for a in get('v7rv_shell') if a['shell']=='8_to_6' and a['obs']==('I0' if i==0 else 'window_'+str(obs)))
    a4=float(sh['A4']);a4e=float(sh['A4_se'])
    x[0]+=delta+a4
    ca=cab[idx];cs=cov[idx]
    assert np.allclose(ca,[[r['A_se']**2+de**2,r['cov_AB']],[r['cov_AB'],r['B_se']**2]],rtol=1e-10,atol=1e-12)
    ca[0,0]+=a4e**2
    soft=w[:2]@dv;se=math.sqrt(w[:2]@cs@w[:2])
    av=delta*w[0];ase=de*abs(w[0]);v4=a4*w[0];s4=a4e*abs(w[0]);new=w@x
    total=math.hypot(r['SE_cov'],ase,s4,se)
    assert math.isclose(new,r['probe']+av+v4+soft,abs_tol=1e-8,rel_tol=1e-12)
    assert math.isclose(new,contract(x,N,nf,charges),abs_tol=1e-8,rel_tol=1e-12)
    out=dict(obs=obs,h=r['h'],C_point='INCOMPLETE',status='MIXED_CUT',A5_cut=1e-10,old_A4_cut=1e-8,old_B4_B5_cut=1e-6,D5_cut=1e-8,
        v6=r['probe'],v6_se=r['SE_cov'],soft=soft,soft_se=se,A5_shell=av,A5_shell_se=ase,A4_shell=v4,A4_shell_se=s4,
        probe=new,stat_quadrature=total,stat_soft_bound=math.hypot(r['SE_cov'],ase,s4)+se,
        stat_linear=r['SE_linear']+ase+s4+se,flags=r['AB_flags']+'|'+q['flag'],cov_AB=ca[0,1]+cs[0,1])
    for j,k in enumerate(names):
        out[k]=x[j]
        out[k+'_se']=math.sqrt(ca[j,j]+cs[j,j]) if j<2 else r[k+'_se']
        out['weighted_'+k]=w[j]*x[j]
    for b,t in zip(('FFF','FFA','FAA','FAf'),colors(x)[[0,1,2,4]]):out[b]=t
    low=read('v7rv_low')
    assert low['columns'][i]==sh['obs'] and low['shells'][2]=='10_to_8'
    out['A4_lower_shell']=w[0]*low['mean'][2][i]
    out['A4_lower_shell_se']=abs(w[0])*low['se'][2][i]
    out['A4_A5_1e10_probe']=new+out['A4_lower_shell']
    out['A4_A5_1e10_stat']=math.hypot(total,out['A4_lower_shell_se'])
    return out
def run():
    ref=read('v7ref')
    fig={a['center']:a['sub'] for a in ref['eec1708_signed_probes']}
    fig['I0']=next(r['LP_plus_residual']/3 for r in ref['eec1708'] if r['order']==3 and r['drop_per_side']==0)
    rows=[]
    for obs in tables()[0]:
        r=evaluate(obs=obs)
        r['fig1708_recovered']=fig[obs]
        r['delta_fig']=r['probe']-fig[obs]
        r['abs_delta_fig']=abs(r['delta_fig'])
        print(obs,*[round(r[x],4) for x in ('v6','soft','A5_shell','A4_shell','probe','stat_quadrature','fig1708_recovered','delta_fig')],r['flags'])
        rows.append(r)
    put('EEC_NNLO_v7',rows)
    r=rows[0]
    obj=dict(complete=False,order='a^3',observable='C_parameter_first_moment',normalization='Born',
        Nc=3,nf=5,three_charges=[2,-1,-1,2,-1],soft_cut='none for finite difference',
        v6=3*r['v6'],soft=3*r['soft'],A5=3*r['A5_shell'],A4=3*r['A4_shell'],estimate=3*r['probe'],
        stat=3*r['stat_quadrature'],stat_with_soft_correlation_bound=3*r['stat_soft_bound'],
        linear_stat=3*r['stat_linear'],A4_extra_shift=3*r['A4_lower_shell'],A4_A5_low=3*r['A4_A5_1e10_probe'],A4_A5_low_stat=3*r['A4_A5_1e10_stat'],value_minus_3525=3*r['probe']-3525,external_table=[3525,3],
        caveat='Statistical uncertainty only. Mixed cuts, rare peaks and subtraction systematics unquantified. Reference not used in assembly.')
    print(obj)
    (R/'v7cpar.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__':run()
