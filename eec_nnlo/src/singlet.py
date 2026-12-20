"""Vector singlet estimate and saved high-statistics comparison. Never adds missing NS terms."""
from pathlib import Path
import numpy as np
import csv,json,math
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
def read(stub):
    return json.loads((R/(stub+'.json')).read_text())
def combine(z,g,q,b,be,v,ve,r,re):
    value=math.fsum([g,q,b,v,r])
    return dict(z=z,ggg=g,qqg=q,qqgg=b,qqgg_se=be,qqQQ_matched=v,qqQQ_se=ve,
       qqQQg_subtracted=r,qqQQg_se=re,S=value,se=math.hypot(be,ve,re),
       SU3_nf5=Sweight()*value,SU3_nf5_se=Sweight()*math.hypot(be,ve,re))
def Sweight(nc=3,charges=(2,-1,-1,2,-1)):
    return (nc**2-1)*(nc**2-4)/nc**2*sum(charges)**2/sum(t*t for t in charges)
def estimate(z,n=10,shifts=4,seed=87288):
    """Fresh Sobol estimate of S (stripped kappa). Small n is for smoke tests only."""
    from singlet_fixed import virtual,rr,compiled
    import singlet_box_mc
    from amplitude_qqg import stripped as qqg
    from amplitude_gpl import stripped as ggg
    if not 0<z<1 or not 2<=shifts<=1000 or n<4:raise ValueError('invalid argument')
    real=compiled()
    def batch(func,dim,shift):
        vals=[]
        for i in range(shifts):
            x=qmc.Sobol(dim,seed=seed+shift+i,scramble=True).random_base2(n)
            v=np.concatenate([func(chunk.T) for chunk in np.array_split(x,max(1,2**(n-10)))])
            if not np.isfinite(v).all():raise ArithmeticError('nonfinite sample, inspect phase space')
            vals.append(v.mean())
        return float(np.mean(vals)),float(np.std(vals,ddof=1)/np.sqrt(shifts))
    b=batch(lambda x:singlet_box_mc.integrand(x,z)[:,-1],4,0)
    v=batch(lambda x:virtual(x,z).sum(axis=1),4,1000)
    r=batch(lambda x:rr(x,z,real).sum(axis=1),7,2000)
    return combine(z,float(ggg(str(z))),float(qqg(str(z))),*b,*v,*r)
def tabulate():
    a={float(v["z"]):float(v["ggg_stripped"]) for v in read('amplitude_ggg')}
    b=read('amplitude_qqg_angles')['points']
    c=read('singlet_box_angles')['evaluations']
    d=read('singlet_fixed_v')['rows']
    e=read('singlet_fixed_r')['rows']
    checks=read('singlet_eik_angles')['points']
    assert len(d)==len(e)==len(checks)==len(c)==9
    table=[]
    for v,r,t in zip(d,e,checks):
        z=v['z']
        assert float(z)==float(r['z'])==float(t['z'])
        u=c[str(float(z))]['stages'][-1]
        v,r=(x['estimates'][-1] for x in [v,r])
        row=combine(z,a[float(z)],float(b[z]['S']['series']),u['mean'][-1],u['se'][-1],
                   v['total'],v['total_se'],r['total'],r['total_se'])
        row['RR_alternative']=t['mean'][3];row['RR_alternative_se']=t['se'][3]
        row['RR_pull']=(r['total']-t['mean'][3])/math.hypot(r['total_se'],t['se'][3])
        table.append(row)
    with (R/'singlet.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=table[0].keys());w.writeheader();w.writerows(table)
    for v in table:print(v['z'],v['S'],v['se'])
    g=6*float(read('moments_ggg_z1mz')['decimal']) if 'decimal' in read('moments_ggg_z1mz') else 6*0.01597562922494588659
    q=6*float(read('amplitude_qqg_contact')['zz']['decimal'])
    h=read('singlet_box_moments')['evaluations']['None']['stages'][-1]
    v=read('singlet_rv_moments')['evaluations']['None']['stages'][-1]
    r=read('reference_rr_main')['stages'][-1]
    ta=combine('Cpar',g,q,h['mean'][2],h['se'][2],v['mean'][3],v['se'][3],r['mean'][2],r['se'][2])
    j=read('singlet_smooth_rv');k=read('singlet_smooth_box')
    data={'Cpar':ta,'QQ_inclusive':v['mean'][2]+r['mean'][1],'QQ_err':math.hypot(v['se'][2],r['se'][1]),
       'JMS_QQ_reference':.10809791262263,'qqgg_inclusive':h['mean'][1],'qqgg_err':h['se'][1],
       'JMS_qqgg_reference':-.0431448816548448,
       'smooth_weight':'6 z (1-z) * 9 binomial(8,k) z^k (1-z)^(8-k), four- and five-body only, no VV',
       'H45_beta':[dict(k=i-3,mean=j['mean'][i]+k['mean'][i]+r['mean'][i],
          se=math.hypot(j['se'][i],k['se'][i],r['se'][i])) for i in range(3,12)]}
    (R/'singlet_moments.json').write_text(json.dumps(data,indent=2))
    print(ta)
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:tabulate()
    else:print(estimate(float(sys.argv[1]),n=int(sys.argv[2]),shifts=int(sys.argv[3])))
