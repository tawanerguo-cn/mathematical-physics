"""A genuinely nested lower edge-cut estimate. Include replica covariance."""
from v6ab_summary import ROOT,D,R,load,stats,cov,vv,json,csv,gzip,np,sys
def merged(x,y):
    assert [t['seed'] for t in x]==[t['seed'] for t in y]
    out=[]
    for r,h in zip(x,y):
        assert abs(r['phase']-h['phase'])<1.e-15
        z={'mean':np.array(r['mean'][:1])+np.array(h['mean']),
           'peak':np.maximum(r['peak'][:1],h['peak'])}
        out.append(z)
    return out
def combine(v,w):
    a,b,c=stats(v);d,e,f=stats(w)
    return (a+d)/2,np.hypot(b,e)/2,np.maximum(c,f)/2
def run(q):
    p=json.loads(gzip.decompress((D/'v6ab.json.gz').read_bytes()))
    variables=('RV','paired','fold')
    t={k:merged(p[k],q[k]) for k in variables}
    print('warnings',[(r['seed'],r['flags']) for block in q.values() for r in block if r['flags']])
    def calc(x):
        return stats(x['RV']),combine(x['paired'],x['fold']),cov(x['RV'])+(cov(x['paired'])+cov(x['fold']))/4
    r,u,c=calc(t)
    dr,du,dc=calc(q)
    v,e=vv()
    z=['I0']+(D/'nine_z.txt').read_text().split()
    rows=[]
    for i,name in enumerate(z):
        row=dict(cut=1.e-7,obs=name)
        for h,l in enumerate('AB'):
            j=h*10+i
            row[l+'3']=v[h,i];row[l+'3_change']=e[h,i]
            for prefix,V,W in (('',r,u),('delta_',dr,du)):
                key=prefix+l
                for suffix,block in (('4',V),('5',W)):
                    row[key+suffix],row[key+suffix+'_se'],row[key+suffix+'_peak']=[a[0,j] for a in block]
                row[key]=row[key+'4']+row[key+'5']+(v[h,i] if not prefix else 0.)
                row[key+'_se']=np.hypot(row[key+'4_se'],row[key+'5_se'])
                row[key+'_flag']='PEAK' if max(row[key+'4_peak'],row[key+'5_peak'])>.5*row[key+'_se'] else 'CUT_ONLY'
        row.update(cov_AB=c[0,i],delta_cov_AB=dc[0,i],n4=len(t['RV']),n5=len(t['fold']),n5_paired=len(t['paired']))
        rows.append(row)
        print(name,*(round(row[k],3) for k in ('A','A_se','delta_A','delta_A_se','B','B_se','delta_B','delta_B_se')))
    with (R/'v6ab_shell.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
if __name__=='__main__':
    arc=D/'v6ab_shell.json.gz'
    if '--archive' in sys.argv:
        shell=dict(RV=load('24_10_15_6400'),paired=load('25_8_16_6500')+load('25_8_16_6512'),
                   fold=sum([load(f'25_8_15_{s}') for s in (6600,6700,6800)],[]))
        arc.write_bytes(gzip.compress(json.dumps(shell).encode(),mtime=0))
    else:shell=json.loads(gzip.decompress(arc.read_bytes()))
    run(shell)
