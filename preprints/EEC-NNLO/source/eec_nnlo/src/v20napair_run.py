"""Independent scrambled Sobol blocks; no fitting on production scrambles."""
import argparse, json, math
import numpy as np
from v20napair import root, read, sample, reference, POWERS

CONTROL=(27.,30.,-2.)
SEEDS=(71383,83531,97453,106003,117191,127663,139573,143503,154733,162791,181003,197341)
PILOT=tuple(range(32571,32583))
ALTERNATE=(211213,229631,235757,249863,255043,265129,272611,281831)

def summarize(rows,ref,control):
    y=np.array(rows)
    q=y[:,1]+(y[:,[0,2,3]]-np.array([x or 0 for x in ref]))@control
    std=lambda a:float(np.std(a,ddof=1))
    return dict(pole=float(y[:,0].mean()),pole_ref=ref[0],pole_sd=std(y[:,0]),
                finite=float(q.mean()),stderr=std(q)/math.sqrt(len(y)),sd=std(q),
                raw=float(y[:,1].mean()),raw_sd=std(y[:,1]),
                endpoint=y[:,2:].mean(0).tolist(),endpoint_ref=ref[1:],
                endpoint_sd=y[:,2:].std(0,ddof=1).tolist(),
                replicas=q.tolist(),components=y.tolist())

def integrate(z,n,seeds,*,powers=POWERS,pilot=False,wide=False):
    if n<3 or len(set(seeds))!=len(seeds) or len(seeds)<2:raise ValueError((n,seeds))
    ref=reference(z)
    control=CONTROL if ref[1] is not None else (CONTROL[0],0.,0.)
    rows=[[],[],[]];directions=[];peaks=[]
    for j,seed in enumerate(seeds):
        ori=seed%2 if pilot else j%2
        directions.append(ori)
        b=sample(z,n,seed,orient=ori,wide=wide,powers=powers).sum(1)
        for k in range(3):
            rows[k].append(b[:2**(n-k)].mean(0).tolist())
        c=b[:,1]+b[:,[0,2,3]]@control
        ix=int(np.argmax(abs(c)))
        peaks.append([ix,float(c[ix])/len(b)])
    result=summarize(rows[0],ref,control)
    result.update(n=n,seeds=list(seeds),control=list(control),orientation=directions,
                  powers=list(powers),largest_signed_term=peaks,wide=bool(wide),
                  prefixes={str(n-k):summarize(rows[k],ref,control) for k in [2,1]})
    if ref[1] is not None:
        data=read('v20angtri_check')['points']
        key=next(k for k in data if k!='C' and float(k)==float(z))
        d=data[key]['values'][4][0]-data[key]['previous'][4][0]
        result['delta_if_previous_pole_ref']=float(control[0]*d)
    return result

def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('--rebuild',action='store_true')
    parser.add_argument('--replace',action='store_true')
    parser.add_argument('--alternate',action='store_true',help='Independent half-angle map only')
    parser.add_argument('angles',nargs='*')
    args=parser.parse_args()
    if args.rebuild:
        from v20napair import build
        build();build(True)
    if args.alternate:
        row=integrate(.5,15,ALTERNATE,powers=(1.8,2.85,2.1,1.45,1.1))
        (root/'results/v20napair_alternate.json').write_text(json.dumps(row,indent=1)+'\n',encoding='utf8')
        print(row['finite'],row['stderr'])
        return
    path=root/'results/v20napair.json'
    if path.exists():
        data=read('v20napair')
    else:
        data=dict(scope='Qpair only, FAf=CF CA TF nf, b=-epsilon, dz. No J2, Qtri, bulk or insertion.',
                  columns=['pole','raw finite','2 J0 sample','2 J1 sample'],
                  largest_signed_term='zero-based index and signed contribution to controlled replica before reference shifts',
                  uncertainty='stderr is scramble SD divided by sqrt(replicas), conditional on reference inputs',
                  points={})
    def save():
        path.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
    for a in args.angles or ['0.50','0.25','0.75','0.10','0.90','0.05','0.95','0.01','0.99']:
        z=f'{float(a):.2f}'
        if float(z)!=float(a) or float(z) not in [.01,.05,.1,.25,.5,.75,.9,.95,.99]:
            raise ValueError('Use integrate() directly at other angles')
        if not args.replace and z in data['points']:continue
        row=integrate(z,16 if z=='0.50' else 14,SEEDS if z=='0.50' else SEEDS[:8])
        data['points'][z]=row
        save()
        print(z,row['finite'],row['stderr'],row['pole'],row['pole_ref'],flush=True)
    if args.replace or 'pilot' not in data:
        data['pilot']=integrate('.5',14,PILOT,pilot=True)
        save()
if __name__=='__main__':run()
