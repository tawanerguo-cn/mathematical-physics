"""Report direct first moment and a fixed equal pool, no external fit.
All replica-scale outputs are descriptive, not calibrated standard errors."""
from v9a import WORK,ROOT,gzip,np,json,sys
from v6ab_summary import cov
from v8b_join import evaluate
import math
R=ROOT/'results';D=ROOT/'data'
arc=D/'v9a.jsonl.gz'
def archive():
    chunks=[(WORK/f's{seed}.json').read_bytes() for start in [9100,9200] for seed in range(start,start+48)]
    arc.write_bytes(gzip.compress(b''.join(chunks),mtime=0))
def summary():
    recs=[json.loads(line) for line in gzip.decompress(arc.read_bytes()).splitlines()]
    batches=[]
    for tag,start in [(0,9100),(3,9200)]:
        data=[r for r in recs if r['tag']==tag]
        assert [r['seed']for r in data]==list(range(start,start+48))
        n=len(data);a=np.array([r['orbit'] for r in data]);b=np.array([r['original'] for r in data])
        vol=np.array([r['phase']for r in data])
        assert np.allclose(a[:,:5,0].sum(1),a[:,-1,0])
        assert np.allclose(b[:,:5,0].sum(1),b[:,-1,0])
        def stat(v):return [v.mean(0).tolist(),(v.std(0,ddof=1)/np.sqrt(n)).tolist()]
        i=int(np.argmax(a[:,-1,2]))
        bat=dict(tag=tag,n=n,power=16,first=start,orbit=stat(a[:,:,0]),unfolded=stat(b[:,:,0]),
            difference=stat(a[:,:,0]-b[:,:,0]),cov=np.cov(a[:,:,0].T).tolist(),
            phase=stat(vol),orbit_pair_norm=np.sqrt(a[:,:,1].mean(0)).tolist(),
            unfolded_pair_norm=np.sqrt(b[:,:,1].mean(0)).tolist(),
            largest=dict(seed=start+i,index=data[i]['peak_index'],absolute=float(a[i,-1,2])),
            nonfinite=sum(d['nonfinite'] for d in data),extended=sum(d['ext'] for d in data),
            quadruple=sum(d['quad']for d in data),l1_quad=float(np.mean([d['l1_quad']for d in data])),
            max_l1_quad=max(d['l1_quad']for d in data))
        batches.append(bat)
    a,b=batches
    avg=(np.array(a['orbit'][0])+np.array(b['orbit'][0]))/2
    mat=(np.array(a['cov'])+np.array(b['cov']))/(4*48)
    assert np.allclose(mat[:5,:5].sum(),mat[5,5])
    old=json.loads((R/'v7a.json').read_text())
    base=old['v6_plus_delta'];other=old['equal_plus_delta']
    v6=json.loads(gzip.decompress((D/'v6ab.json.gz').read_bytes()))
    cov5=float((cov(v6['fold'])+cov(v6['paired']))[0,0]/4)
    v8=evaluate(obs='I0')
    def estimate(mu,var,w6):
        # w6 is the new weight of the original v6 A5 sample; only that
        # sample carries covariance with the original v6 B5.
        delta=72*(mu-base[0])
        dv=72**2*(var-base[1]**2)+2*72*8*(w6-1)*cov5
        return dict(A5=float(mu),scale_A5=float(np.sqrt(var)),weight_v6=w6,
          mixed=float(3*v8['probe']+delta),scale_mixed=float(np.sqrt(9*v8['stat_quadrature']**2+dv)),
          lowered_A4=float(3*v8['A4_A5_1e10_probe']+delta),scale_lowered_A4=float(np.sqrt(9*v8['A4_A5_1e10_stat']**2+dv)))
    return dict(batches=batches,columns=['above_1e-6','7_to_6','8_to_7','9_to_8','10_to_9','above_1e-10'],
       mean=avg.tolist(),scale=np.sqrt(np.diag(mat)).tolist(),covariance=mat.tolist(),cov_shared_B5=cov5,
       old=estimate(base[0],base[1]**2,1.),direct=estimate(avg[-1],mat[-1,-1],0.),
       equal_pool=estimate((avg[-1]+other[0])/2,(mat[-1,-1]+other[1]**2)/4,.25),
       technical_cuts=True,raw_second_moment_finite=False,
       note='All scales are empirical replica dispersions only. Pole subtraction used for local tests only. No C(z) point.')
if __name__=='__main__':
    if '--archive' in sys.argv:archive()
    obj=summary()
    for row in obj['batches']:print(row['tag'],row['orbit'],row['unfolded'],row['largest'])
    print({k:v for k,v in obj.items() if k not in ('batches','covariance')})
    (R/'v9a.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
