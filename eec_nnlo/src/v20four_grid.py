"""Recompute the measured four-body series at specified orders and compare
the projected double pole to the NLO-based v17 formula. No values are fitted."""
from v20four import root,raw,combine,names,build,exe
import csv,json,time,argparse
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def points(tag):
    return {float(z):w for z,w in json.loads((root/f'results/{tag}.json').read_text(encoding='utf-8'))['points'].items() if z!='C'}

def write(path,data):
    path.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf-8')

def run(args):
    old=points('v11weight')
    grid=points('v9cone_grid')
    pole=points('v17check_double')
    forest=points('v19insert')
    angular=points('v19extend')
    col=points('v19col')
    match=points('v4b_match')
    with (root/'results/singlet_pole_48.csv').open() as f:
        sing={float(r['z']):float(r['RR_single_pole']) for r in csv.DictReader(f)}
    output=root/'results'/('v20four'+args.tag+'.json')
    if not exe.exists():build()
    out=dict(scope='Born CDR angular cut, b=-epsilon. Regular insertion only. RR also requires the single-angle and bulk terms.',
             names=names,raw_powers=list(range(-2,3)),regular_powers=[0,1,2],points={})
    t=time.monotonic()
    def compare(y,x):
        return float(np.max(np.abs(y-x)/(1+np.abs(x))))
    def job(arg):
        z,n=arg
        B=raw(z,n,mapping=args.mapping,az=args.az)
        return z,n,B
    with ThreadPoolExecutor(args.jobs) as pool:
        for z,n,B in pool.map(job,[(z,n)for n in args.orders for z in args.angles]):
            d=forest[z]
            D=np.array(d['D'],float)
            C=np.array(col[z]['values'],float)
            A=np.array(angular[z]['values'],float)
            val=combine(B,d['O'],C)
            RR=val[:5,2:]+D[:,2:]+C[:,2:]+A
            signs=np.array([1,-1,1,-1,1])
            prev=np.vstack([np.array(old[z]['21']),np.array(grid[z]['22'])])*signs
            N=match[z]
            ref=np.array(N['gg']+[N['direct']],float)[:,:3]*signs[:3]
            norm=1+abs(D[0,0]/2)
            pred=np.array(pole[z]['value'][:5],float)
            a=dict(order=n,mapping=args.mapping,az=args.az,raw=B.tolist(),regular=val[:,2:].tolist(),
                   high=val[:,:2].tolist(),double=RR[:,0].tolist(),
                   double_reference=pred.tolist(),
                   high_scaled=float(np.max(abs(val[:,:2]))/norm),
                   double_scaled=float(np.max(abs(RR[:,0]-pred))/norm),
                   singlet_pole_scaled=compare(-B[5,3],sing[z]),
                   nlo_scaled=float(np.max(abs(B[6:9,:3]-ref))/norm),
                   previous_scaled=compare(np.vstack([B[:5],B[6:]]),prev))
            v=out['points'].setdefault(f'{z:.2f}',{})
            if v:
                a['coarse']={k:w for k,w in v.items() if k!='coarse'}
                a['scaled_change']=compare(np.array(v['regular']),val[:,2:])
            print('%.2f'%z,n,round(time.monotonic()-t,1),*(f'{a.get(k,0):.4g}' for k in (
                  'high_scaled','double_scaled','singlet_pole_scaled','nlo_scaled','previous_scaled','scaled_change')),flush=True)
            v.update(a)
            write(output,out)
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--tag',default='_initial')
    parser.add_argument('--mapping',type=int,default=2)
    parser.add_argument('--az',type=int,default=0)
    parser.add_argument('--orders',type=int,nargs='+',default=[13,19])
    parser.add_argument('--angles',type=float,nargs='+',default=[.5,.1,.9,.25,.75,.05,.95,.01,.99])
    run(parser.parse_args())
