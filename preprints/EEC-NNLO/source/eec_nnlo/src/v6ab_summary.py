"""Merge uncut VV and the four common RV/RR edge cuts."""
import json,csv,numpy as np,gzip,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v6ab'
R=ROOT/'results'
D=ROOT/'data'
def load(name):
    return [json.loads(s) for s in (WORK/(name+'.jsonl')).read_text().splitlines() if s.endswith('}')]
def vv():
    a,b=np.array([r['h1'] for r in json.loads((R/'v6ab_vv.json').read_text())[-2:]])
    with (R/'reference_vv_moments.csv').open() as f:
        m=[r for r in csv.DictReader(f) if r['precision']=='r8' and float(r['y0'])==0 and int(r['k'])==0 and int(r['n'])==24]
    v=np.array([[float(r[k]) for k in 'AB'] for r in m])
    return np.vstack([v[0],b[:,:2]]).T,np.vstack([v[1]-v[0],b[:,:2]-a[:,:2]]).T
def stats(rows):
    x=np.array([r['mean'] for r in rows])[:,:,:20]
    err=x.std(axis=0,ddof=1)/np.sqrt(len(rows))
    peak=np.array([r['peak'] for r in rows])[:,:,:20].max(axis=0)/len(rows)
    return x.mean(0),err,peak
def cov(rows):
    x=np.array([r['mean'] for r in rows])
    x=x-x.mean(axis=0)
    return (x[:,:,:10]*x[:,:,10:20]).mean(0)/(len(rows)-1)
def run(data):
    rv,rr,fold,paired=(data[k] for k in ('RV','RR','fold','paired'))
    assert len(rv)==16 and len(rr)==24 and len(fold)==48
    print('counterterm audit',[(r['seed'],r['flags']) for block in data.values() for r in block if r['flags']])
    assert len(paired)==len(rr) and [r['seed'] for r in rr]==[r['seed'] for r in paired]
    assert all(y['phase']==p['phase'] and np.array_equal(np.asarray(y['mean'])[:,10:],np.asarray(p['mean'])[:,10:]) for y,p in zip(rr,paired))
    a,b,c=stats(fold)
    plain=stats(rr)
    d,e,f=stats(paired)
    # Equal point counts. Only one B copy from each seed.
    blocks={4:stats(rv),5:((a+d)/2,np.hypot(b,e)/2,np.maximum(c,f)/2)}
    covariance=cov(rv)+(cov(fold)+cov(paired))/4
    change=np.array([x['mean'] for x in paired])-np.array([x['mean'] for x in rr])
    paired_se=change.std(axis=0,ddof=1)/np.sqrt(len(rr))
    s3,d3=vv()
    cuts=data['RV'][0]['cut']
    z=['I0']+(D/'nine_z.txt').read_text().split()
    rows=[]
    for j,c in enumerate(cuts):
        for i,a in enumerate(z):
            r=dict(cut=c,obs=a)
            for h,L in enumerate('AB'):
                r[L+'3']=s3[h,i]
                r[L+'3_change']=d3[h,i]
                for n in ("4","5"):
                    mu,se,peak=(x[j,i+h*10] for x in blocks[int(n)])
                    r[L+n]=mu;r[L+n+'_se']=se;r[L+n+'_peak']=peak
                r[L]=sum(r[L+str(q)] for q in (3,4,5))
                r[L+'_se']=np.hypot(r[L+'4_se'],r[L+'5_se'])
                r[L+'_flag']='PEAK' if max(r[L+'5_peak'],r[L+'4_peak'])>.5*r[L+'_se'] else 'CUT_ONLY'
            r.update(n4=len(rv),n5=len(fold),n5_plain=len(rr),cov_AB=covariance[j,i],
                     A5_plain=plain[0][j,i],A5_plain_se=plain[1][j,i],
                     A5_paired=d[j,i],A5_paired_se=e[j,i],A5_plain_peak=plain[2][j,i],
                     A5_delta_se=paired_se[j,i],A5_independent=stats(fold)[0][j,i],
                     A5_independent_se=b[j,i],n5_paired=len(paired))
            rows.append(r)
            if i==0:print(c,[(L,r[L],r[L+'_se']) for L in 'AB'])
    with (R/'v6ab.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
if __name__=='__main__':
    arc=D/'v6ab.json.gz'
    if len(sys.argv)>1:
        data=dict(RV=load('4_10_15_6400'),RR=load('5_8_16_6500'),fold=sum([load(f'15_8_15_{s}') for s in (6600,6700,6800)],[]))
        data['paired']=sum([load(f'15_8_16_{s}') for s in (6500,6506,6512,6518)],[])
        if '--archive' in sys.argv:
            arc.write_bytes(gzip.compress(json.dumps(data).encode(),mtime=0))
    else:data=json.loads(gzip.decompress(arc.read_bytes()))
    run(data)
