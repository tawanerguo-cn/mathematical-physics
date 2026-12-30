"""Vector singlet: new mixed evaluation. Fixed-recoil QMC + analytic two-gluon cut.
The regulated polynomial coefficients use a different (global) soft mapping.
"""
from pathlib import Path
from multiprocessing import Pool
from scipy.stats import qmc
import numpy as np, json, math, csv, time, sys
import singlet_eik_angles as rr
from singlet_fixed import virtual
ROOT=rr.ROOT
dst=ROOT/'results'
def read(name):return json.loads((dst/(name+'.json')).read_text())
def block(args):
    z,seed,m,kind=args
    if kind=='RR':
        x=qmc.Sobol(7,seed=seed).random_base2(m)
        out=np.empty((len(x),4))
        lib.eik_angle(len(x),float(z),x,out)
        out=out[:,:3]
    elif kind=='RV':
        x=qmc.Sobol(4,seed=seed).random_base2(m)
        out=np.concatenate([virtual(q.T,float(z)) for q in np.array_split(x,2**(m-9))])
    else:raise ValueError(kind)
    assert np.isfinite(out).all()
    return [out.mean(axis=0).tolist(),float(out[:len(x)//2].sum(axis=1).mean()),float(abs(out.sum(axis=1)).max())]
def run(kind,power,seeds,nproc):
    global lib
    if kind=='RR':
        lib=rr.compiled();assert rr.verify(lib)<1e-7
    seed=(438177 if kind=='RR' else 560137)
    t=time.time()
    info={'kind':kind,'mapping':'fixed','seed':seed,'count':seeds,'power':power,'points':{}}
    with Pool(nproc) as pool:
        for z in (ROOT/'data/nine_z.txt').read_text().split():
            data=pool.map(block,[(z,seed+i,power,kind) for i in range(seeds)])
            a=np.array([d[0] for d in data]);y=a.sum(axis=1)
            q=dict(mean=float(y.mean()),se=float(y.std(ddof=1)/np.sqrt(seeds)),half=float(np.mean([d[1] for d in data])),
                max_abs=max(d[2] for d in data),per_seed=a.tolist())
            info['points'][z]=q
            print(z,q['mean'],q['se'],q['half'],q['max_abs'],time.time()-t,flush=True)
            (dst/('singlet3_'+kind+'.json')).write_text(json.dumps(info,indent=2)+'\n')
def assemble():
    r,v=[read('singlet3_'+k)['points'] for k in ('RR','RV')]
    old=list(csv.DictReader((dst/'singlet.csv').open()))
    gg={k['z']:k['values'][-1][-1] for k in read('si3series')['rows']}
    gg['0.99']=read('si3tail')['tail']['126']
    q=read('singlet_box_angles')['evaluations']
    rows=[]
    for row in old:
        z=row['z']
        qq=np.array(q[z]['per_seed'])[:,:2].sum(1)
        qqSE=float(qq.std(ddof=1)/np.sqrt(len(qq)))
        QQ=float(qq.mean())
        bc=float(gg[z])
        VV=float(row['ggg'])+float(row['qqg'])
        S=VV+QQ+bc+r[z]['mean']+v[z]['mean']
        se=math.hypot(qqSE,r[z]['se'],v[z]['se'])
        # The old qg+qqbar QMC and VV are shared. Only compare the independent RR+RV4 layers.
        pull=(r[z]['mean']+v[z]['mean']-float(row['qqQQ_matched'])-float(row['qqQQg_subtracted']))/math.hypot(
            r[z]['se'],v[z]['se'],float(row['qqQQ_se']),float(row['qqQQg_se']))
        rows.append(dict(z=z,VV=VV,box_qq_qg=QQ,box_qq_qg_se=qqSE,box_gg=gg[z],RR=r[z]['mean'],RR_se=r[z]['se'],
            RV4=v[z]['mean'],RV4_se=v[z]['se'],S=S,SE=se,SU3_nf5=S*40/99,SU3_nf5_se=se*40/99,
            legacy_total=float(row['S']),independent_4q_layers_pull=pull,full_C='incomplete'))
        print(z,S,se,pull)
    with (dst/'singlet3_angles.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
    if len(sys.argv)==1:assemble()
    else:run(sys.argv[1],*map(int,sys.argv[2:]))
