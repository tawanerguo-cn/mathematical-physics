"""Add independent B4/B5 low shells only once, preserving signed probes."""
from v8b import ROOT,WORK,json,gzip,sys,np
import v7join,math
from v6join import put,weights,contract,colors
from functools import lru_cache
R=ROOT/'results'
path=ROOT/'data/v8b.jsonl.gz'
@lru_cache(None)
def table():
    with gzip.open(path,'rt') as f:recs=[json.loads(s) for s in f]
    sums={}
    for n,start,num in [(4,8450,16),(5,8550,48)]:
        a=[z for z in recs if z['n']==n]
        assert [z['seed'] for z in a]==list(range(start,start+num))
        X=np.array([z['value'] for z in a])
        assert np.allclose(X[:,0]+X[:,1],X[:,2])
        D=np.array([z['delta'] for z in a])
        P=np.array([z['peak'] for z in a])
        volume=np.array([z['volume']for z in a])
        sums[n]=dict(num=num,quad=sum(z['quad'] for z in a),mean=X.mean(0).tolist(),
          se=(X.std(0,ddof=1)/np.sqrt(num)).tolist(),peak=(P.max(0)/num).tolist(),
          precision=D.mean(0).tolist(),precision_se=(D.std(0,ddof=1)/np.sqrt(num)).tolist(),
          phase=volume.mean(0).tolist(),phase_se=(volume.std(0,ddof=1)/np.sqrt(num)).tolist(),
          covariance=(np.cov(X.reshape(num,-1).T)/num).tolist())
    return sums
def evaluate(*,obs,N=3,nf=5,charges=(2,-1,-1,2,-1)):
    i=v7join.tables()[0].index(obs);t=table()
    r=v7join.evaluate(obs=obs,N=N,nf=nf,charges=charges)
    w=weights(N,nf,charges)
    r['B4_B5_cut']=1.e-8;r.pop('old_B4_B5_cut')
    b=r['B'];se=r['stat_quadrature'];r['v7']=r['probe'];r['v7_se']=se
    d=0.;err=0.
    for n in (4,5):
        a=t[n]['mean'][2][i];s=t[n]['se'][2][i];p=t[n]['peak'][2][i]
        r[f'B{n}_unweighted_shell']=a;r[f'B{n}_unweighted_se']=s
        r[f'B{n}_unweighted_peak']=p
        r['flags']+='|'+('PEAK' if p>.5*s else 'CUT_ONLY')
        d+=a;err=math.hypot(err,s);r['stat_linear']+=abs(w[1])*s
        r['stat_soft_bound']=math.hypot(r['stat_soft_bound']-r['soft_se'],abs(w[1])*s)+r['soft_se']
    r['B']=b+d;r['B_se']=math.hypot(r['B_se'],err);r['weighted_B']=r['B']*w[1]
    r['B_shell']=d*w[1];r['B_shell_se']=err*abs(w[1]);r['probe']+=r['B_shell']
    r['stat_quadrature']=math.hypot(r['stat_quadrature'],r['B_shell_se'])
    r['A4_A5_1e10_probe']+=r['B_shell'];r['A4_A5_1e10_stat']=math.hypot(r['A4_A5_1e10_stat'],r['B_shell_se'])
    x=np.array([r[k]for k in ('A','B','C_ant','D','FFf','Fff','S')])
    r['FFA'],r['FAA']=colors(x)[[1,2]]
    assert np.isclose(r['probe'],contract(x,N,nf,charges),rtol=1.e-12)
    return r
def bounds(a,b):
    """Five-body shell volume, exact single-edge CDF with Bonferroni errors."""
    if not 0<a<b<.25:raise ValueError('bad shell')
    def F(x):
        return x/12+x*x*(.25+math.log(x)/4)+x**3*(math.log(x)/6-11/36)-x**4/48
    def H(x):return x*x*(15*(.25-math.log(x))+7.5)
    exact=10*(F(b)-F(a))
    return exact-H(b),exact+H(a)
def main():
    if '--archive' in sys.argv:
        with gzip.open(path,'wt') as f:
            for n,start,num in [(4,8450,16),(5,8550,48)]:
                for j in range(num):f.write((WORK/f'b{n}_{start+j}.json').read_text())
    labels=v7join.tables()[0]
    rows=[evaluate(obs=obs) for obs in labels]
    t=table();r=rows[0]
    obj=dict(complete=False,columns=labels,shells=['7_to_6','8_to_7','8_to_6'],summary=t,
        phase_bounds5=[bounds(a,b) for a,b in [(1.e-7,1.e-6),(1.e-8,1.e-7),(1.e-8,1.e-6)]],
        Born_Cpar_shift=3*r['B_shell'],shift_se=3*r['B_shell_se'],
        mixed_Born_Cpar=3*r['probe'],stat=3*r['stat_quadrature'],stat_linear=3*r['stat_linear'],
        A4_lower_Born_Cpar=3*r['A4_A5_1e10_probe'],A4_lower_stat=3*r['A4_A5_1e10_stat'])
    print({k:v for k,v in obj.items() if k!='summary'})
    for n in (4,5):
        a=t[n]
        print(n,a['quad'],np.array([a[k] for k in ('mean','se','peak','precision','precision_se')])[:,:,0])
    put('v8b',rows)
    (R/'v8b.json').write_text(json.dumps(obj,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':main()
