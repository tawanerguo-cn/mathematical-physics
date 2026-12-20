from v10a import ROOT,WORK,json,gzip,np,sys
from v9a_join import summary as previous
def archive():
    rows=[(WORK/f's{j}.json').read_bytes() for i in (10100,10400) for j in range(i,i+60)]
    (ROOT/'data/v10a.jsonl.gz').write_bytes(gzip.compress(b''.join(rows),mtime=0))
def summary():
    rows=[json.loads(l)for l in gzip.decompress((ROOT/'data/v10a.jsonl.gz').read_bytes()).splitlines()]
    assert len(rows)==120 and len({r['seed'] for r in rows})==120
    batches=[]
    keys=['old','corrected','broad','baseline','spin','soft']
    for tag in [0,3]:
        group=[r for r in rows if r['tag']==tag]
        assert len(group)==60
        for r in group:assert abs(r['corrected'][0]-r['old'][0]-r['soft'][0]-r['spin'][0])<1e-8
        def stats(a):
            return [float(np.mean(a)),float(np.std(a,ddof=1)/np.sqrt(len(a)))]
        obj={k:stats([r[k][0]for r in group])for k in keys}
        obj.update(phase=stats([r['phase']for r in group]),max_check=max(r['check']for r in group),peaks={k:max(r[k][2]for r in group)for k in keys},max_quad=sum(r['l1_quad']for r in group)/len(group),tag=tag)
        for k in ('ext','quad','nonfinite','nsoft','nspin'):obj[k]=sum(r[k]for r in group)
        batches.append(obj)
    base=previous()['direct']
    def merge(k):
        return [sum(r[k][0] for r in batches)/2,sum(r[k][1]**2 for r in batches)**.5/2]
    out={k:merge(k) for k in keys}
    val,scale=out['corrected']
    return dict(combined=out,batches=batches,count=len(rows)*65536,
            mixed=base['mixed']+72*(val-base['A5']),
            dispersion=(base['scale_mixed']**2+72**2*(scale**2-base['scale_A5']**2))**.5,
            note='Technical-cut diagnostic only. Ordinary A5 expectation not established. No D40 split correction included.')
if __name__=='__main__':
    if '--archive' in sys.argv:archive()
    out=summary();print(out)
    (ROOT/'results/v10a.json').write_text(json.dumps(out,indent=1)+'\n')
