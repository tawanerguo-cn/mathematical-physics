"""Recombine deterministic H, SS with corresponding R and the v3 analytic base."""
from v20ab_point import *
from v20ab_table import data

def join(level):
    sets=[('L0_20',10,14),('L1_32',14,21),('L2_44q',18,27)]
    label,k,m=sets[level]
    d=ROOT/'results'/('v20ab_join_'+label+'.json')
    base={float(r['z']):r for r in json.loads((ROOT/'results/series3.json').read_text(encoding='utf-8'))['points']}
    b=bind(False)
    out=json.loads(d.read_text(encoding='utf-8')) if d.exists() else []
    for row in data('full_'+label):
        z=row['z']
        if any(t['z']==z for t in out):continue
        t0=time.time()
        terms=[]
        h0=2*float(base[z]['H0'])/3
        for a in row['nodes']:
            u=a['u']
            n=m+int(-np.log(u)*1.6)
            hp,hq=virtual(z,u,n,True)
            terms.append(dict(u=u,w=a['weight'],n=n,hpp=hp,hps=hq,sub=hp+hq-h0))
        H=sum(t['w']*t['sub'] for t in terms)
        rr,hh,_=ss(z,k,b)
        local=float(base[z]['base'])
        total=local+H+rr+hh+row['R']
        summary=dict(z=z,full=total,base=local,H=H,RR_SS=rr,H_SS=hh,R=row['R'],
                     diff_vs_old_others=total-row['full_with_v2_others'],
                     virtual=terms,ss_order=k,elapsed=time.time()-t0)
        print(label,z,total,H,rr,hh,summary['diff_vs_old_others'],summary['elapsed'],flush=True)
        out.append(summary)
        d.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':
    for label in map(int,sys.argv[1:]):join(label)
