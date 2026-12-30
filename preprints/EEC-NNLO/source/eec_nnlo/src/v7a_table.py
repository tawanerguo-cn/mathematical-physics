"""Summarize independent A5 batches and the paired shell difference."""
from pathlib import Path
import csv,json,sys,math,gzip
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
SPECS=[(8,7200,48),(108,7300,64),(208,7400,96)]
ARCHIVE=ROOT/'data/v7a.jsonl.gz'
def archive():
    lines=[]
    for m,s,n in SPECS:
        q=(ROOT/f'build/v7a/table_{m}_{s}.jsonl').read_bytes().splitlines(keepends=True)
        assert len(q)==n
        lines+=q
    ARCHIVE.write_bytes(gzip.compress(b''.join(lines),mtime=0))
def summary():
    inp=[json.loads(x) for x in gzip.decompress(ARCHIVE.read_bytes()).splitlines()]
    N=len(inp);assert N==sum(n for m,s,n in SPECS)
    arrays=[];out=[]
    for m,s,n in SPECS:
        rr=[u for u in inp if u['mode']==m]
        assert [u['seed'] for u in rr]==list(range(s,s+n))
        assert all(u['power']==16 for u in rr)
        a=np.array([u['rows'] for u in rr])
        assert a.shape==(n,9,7) and np.isfinite(a).all()
        assert np.max(abs(a[:,:,1]-a[:,:,4:].sum(2)))<1e-10
        if m!=8:assert np.count_nonzero(a[:,:5,1:])==0
        arrays.append(a)
        out.append(dict(mode=m,first=s,n=n,quad=sum(u['quad'] for u in rr),nonfinite=sum(u['nonfinite'] for u in rr),
                        max_correction=max(abs(u['max_change']) for u in rr),
                        mean_absolute_replay_change=sum(u['correction_l1'] for u in rr)/n,
                        mean_absolute_replay_change10=sum(u['correction_l1_10'] for u in rr)/n,
                        phase=float(np.mean([u['volume'] for u in rr])),
                        phase_se=float(np.std([u['volume'] for u in rr],ddof=1)/np.sqrt(n))))
    rows=[]
    for k in range(7,11):
        for name,idx in (('shell',slice(k-2,k-1)),('delta',slice(5,k-1))):
            batches=[];ctrl=[];peaks=[]
            for (m,s,n),a in zip(SPECS,arrays):
                q=a[:,idx,:]
                x=q[:,:,1].sum(1);batches.append(x)
                y=q[:,:,2].sum(1);ctrl.append(y)
                peak=q[:,:,3].max();peaks.append(peak)
                rows.append(dict(entry=name,cut=10.**-k,seed=s,n=n,A5=x.mean(),se=x.std(ddof=1)/np.sqrt(n),
                                 uncompensated=y.mean(),uncompensated_se=y.std(ddof=1)/np.sqrt(n),peak=peak/n))
            def combine(batch):
                return np.concatenate(batch).mean(),np.sqrt(sum(len(x)*x.var(ddof=1) for x in batch))/N
            delta,se=combine(batches);old,ose=combine(ctrl)
            rows.append(dict(entry=name,cut=10.**-k,seed='all',n=N,A5=delta,se=se,
                             uncompensated=old,uncompensated_se=ose,peak=max(peaks)/N))
    f=ROOT/'results/v7a_shell.csv'
    with f.open('w') as z:
        w=csv.DictWriter(z,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    base=arrays[0][:,:5,1].sum(1)
    C=np.cov(base,batches[0],ddof=1)[0,1]/N
    with (ROOT/'results/v6ab.csv').open() as z:
        prev=next(r for r in csv.DictReader(z) if r['obs']=='I0' and float(r['cut'])==1e-6)
    b6=float(prev['A5']);v6=float(prev['A5_se'])**2
    b7=base.mean();v7=base.var(ddof=1)/len(base)
    def pair(x,v):return [float(x),float(math.sqrt(v))]
    obj=dict(observable='I0_A5',common_cut=[1e-6,1e-10],batches=out,labels=['value','replica_se'],
             base_v6=pair(b6,v6),base_v7=pair(b7,v7),base_v7_cov_delta=C,
             base_equal=pair((b6+b7)/2,(v6+v7)/4),delta=pair(delta,se*se),
             v6_plus_delta=pair(b6+delta,v6+se*se),v7_plus_delta=pair(b7+delta,v7+se*se+2*C),
             equal_plus_delta=pair((b6+b7)/2+delta,(v6+v7)/4+se*se+C),
             delta_SU3_C_parameter=pair(72*delta,72**2*se*se),technical_cut_only=True,
             note='A5 only. No A4 adjustment. The technical tail below 1e-10 is not included.')
    (ROOT/'results/v7a.json').write_text(json.dumps(obj,indent=1)+'\n')
    return obj
if __name__=='__main__':
    if '--archive' in sys.argv:archive()
    print(json.dumps(summary(),indent=1))
