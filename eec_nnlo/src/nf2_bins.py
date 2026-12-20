"""Bin integrals of the final GPL expression and two independent MC runs."""
from pathlib import Path
import csv,json
import mpmath as m
from eec import Cff
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/"results"
@lru_cache(None)
def nodes(n):
    a,b=m.gauss_quadrature(n,'legendre')
    return list(zip((a+ m.ones(n,1))/2,b/2))
def calc(arg):
    i,n,k=arg
    m.mp.dps=60
    edge=i in (0,49)
    res=[m.mpf(0)]*5
    for t,w in nodes(k if edge else n):
        if edge:
            w*=5*t**4
            z=t**5/50
            if i==49:z=1-z
        else:z=(i+t)/50
        f=w*2*z*(1-z)*Cff(m.nstr(z,54),digits=15)
        for j in range(5):res[j]+=f; f*=z
    return res
def table(stub):
    with (R/(stub+'.csv')).open() as f:return list(csv.DictReader(f))
def run():
    m.mp.dps=47
    mc={j:table("reference_nf2"+("_y8" if j==8 else "")+"_bins") for j in (8,10)}
    ref={j:table("reference_nf2"+("_y8" if j==8 else "")+"_moments") for j in mc}
    alt=table('bubbles_bins')
    with ProcessPoolExecutor(4) as pool:
        full=list(pool.map(calc,[(i,9,22) for i in range(50)]))
        small=list(pool.map(calc,[(i,6,16) for i in range(50)]))
    def col(data,x,key):
        r={}
        for j,t in data.items():
            y=m.mpf(t[key]);e=m.mpf(t['Cff_err'])
            r.update({f'y{j}_'+l:m.nstr(v,12) for l,v in
                      [('mc',y),('sigma',e),('diff',x-y),('absdiff',abs(x-y)),('pull',(x-y)/e)]})
        return r
    rows=[]
    for i,(values,coarse) in enumerate(zip(full,small)):
        x=values[0]
        y=m.mpf(alt[i]["Cff_avg"])
        r=dict(z_lo=i/50,z_hi=(i+1)/50,z_mid=(i+.5)/50,weighted_mean=m.nstr(x,17),
               GL_shift=m.nstr(abs(coarse[0]-x),6),direct=m.nstr(y,16),direct_diff=m.nstr(x-y,6))
        for j in mc:
            assert float(mc[j][i]['z_lo'])==i/50 and float(mc[j][i]['z_hi'])==(i+1)/50
        rows.append({**r,**col({j:mc[j][i] for j in mc},x,'Cff_avg')})
    with (R/'nf2_bin_comparison.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    def summed(v,k):return m.fsum(t[k] for t in v)/50
    moments=[]
    for k in range(5):
        x=summed(full,k)
        moments.append(dict(k=k,analytic_GL=m.nstr(x,18),shift=m.nstr(abs(x-summed(small,k)),6),
                   **col({j:ref[j][k] for j in ref},x,'Cff_moment')))
    x=-m.mpf(71092151)/132300+296*m.pi**4/175+1390*m.pi**2/81+3115124*m.zeta(3)/11025
    diag={'moments':moments,'exact_k0':str(x/3),'GL_k0_abs':str(abs(x/3-summed(full,0))),
          'max_abs':{k:max(abs(float(t[k])) for t in rows) for k in ('GL_shift','direct_diff','y8_pull','y10_pull')},
          'counts_abs_pull_gt2':{k:sum(abs(float(t[k]))>2 for t in rows) for k in ('y8_pull','y10_pull')},
          'mean_pull_squared':{k:sum(float(t[k])**2 for t in rows)/50 for k in ('y8_pull','y10_pull')},
          'quantity':'bin mean of 2 z (1-z) Cff. Errors MC only. Pull = (analytic-MC)/MCerr. Bins correlated.'}
    (R/'nf2_bin_stats.json').write_text(json.dumps(diag,indent=2))
    print(json.dumps(diag,indent=2))
if __name__=='__main__':run()
