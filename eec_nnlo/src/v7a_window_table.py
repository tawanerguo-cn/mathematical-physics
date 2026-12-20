"""Assemble A5 window and moment updates with full replica covariance."""
import csv,gzip,json,sys
from v7a_table import ROOT,SPECS,ARCHIVE,np
ARC=ROOT/'data/v7a_windows.jsonl.gz'
def pack():
    items=[]
    for m,s,n in SPECS:
        rows=(ROOT/f'build/v7a/wtable_{m//100}_{s}.jsonl').read_bytes().splitlines(keepends=True)
        assert len(rows)==n
        items.extend(rows)
    ARC.write_bytes(gzip.compress(b''.join(items),mtime=0))
def old():
    dat=json.loads(gzip.decompress((ROOT/'data/v6ab.json.gz').read_bytes()))
    def cov(tag):
        r=dat[tag];assert all(x['cut'][0]==1e-6 for x in r)
        X=np.array([x['mean'][0][:20] for x in r])
        return np.cov(X.T)/len(X)
    c5=(cov('fold')+cov('paired'))/4
    cab=cov('RV')+c5
    return c5,cab
def val(a):
    return np.asarray(a).tolist()
def assemble():
    rows=[json.loads(x) for x in gzip.decompress(ARC.read_bytes()).splitlines()]
    i0=[json.loads(x) for x in gzip.decompress(ARCHIVE.read_bytes()).splitlines()]
    assert [x['seed'] for x in rows]==[x['seed'] for x in i0]
    with (ROOT/'results/v6ab.csv').open() as f:
        prev=[r for r in csv.DictReader(f) if float(r['cut'])==1e-6]
    labels=[r['obs'] for r in prev]
    assert labels==['I0']+(ROOT/'data/nine_z.txt').read_text().split()
    c5,cab=old()
    np.testing.assert_allclose(np.diag(c5)[:10]**.5,[float(r['A5_se']) for r in prev])
    np.testing.assert_allclose(np.diag(cab[:10,10:]),[float(r['cov_AB']) for r in prev])
    N=len(rows);assert N==208
    inp=np.array([x['shells'] for x in rows])
    assert inp.shape==(N,4,10) and np.isfinite(inp).all()
    # Use the previously archived I0 as the first column, with its exact
    # peak selection. The other 9 columns share all random coordinates.
    chk=np.array([x['rows'] for x in i0])[:,5:,1]
    mismatch=np.abs(chk-inp[:,:,0])
    inp[:,:,0]=chk
    delta=inp.sum(1)
    cov=np.zeros((10,10));batch=[]
    for m,s,n in SPECS:
        i=[j for j,r in enumerate(rows) if r['group']==m//100]
        assert len(i)==n and [rows[j]['seed'] for j in i]==list(range(s,s+n))
        c=np.cov(delta[i].T)
        cov+=c*n/N**2
        batch.append(dict(first_seed=s,n=n,mean=val(delta[i].mean(0)),se=val(np.sqrt(np.diag(c)/n)),
                         quad=sum(rows[j]['quad'] for j in i)))
    peak=np.max([r['peak'] for r in rows],0)/N
    peak[0]=max(max(t[3] for t in r['rows'][5:]) for r in i0)/N
    err=np.diag(cov)**.5
    mean=delta.mean(0)
    c5[:10,:10]+=cov;cab[:10,:10]+=cov
    base=json.loads((ROOT/'results/v7a.json').read_text())
    np.testing.assert_allclose([mean[0],err[0]],base['delta'])
    out=[]
    for j,r in enumerate(prev):
        out.append(dict(obs=labels[j],delta_A5=mean[j],delta_A5_se=err[j],delta_A5_peak=peak[j],
                      A5=float(r['A5'])+mean[j],A5_se=c5[j,j]**.5,
                      flag='PEAK' if peak[j]>err[j]*.5 else 'CUT_ONLY'))
    with (ROOT/'results/v7a_windows.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    odd=[]
    for j in range(1,5):
        k=10-j
        odd.append(dict(obs=labels[j],mirror=labels[k],odd=(mean[j]-mean[k])/2,
                  odd_se=(cov[j,j]+cov[k,k]-2*cov[j,k])**.5/2))
    obj=dict(labels=labels,n=N,cut=[1.e-6,1.e-10],batches=batch,
             delta=val(mean),cov_delta=val(cov),odd=odd,shells=val(inp.mean(0)),
             cov_order='A then B, each in labels order. Update to A5 only.',
             cov_A5_B5=val(c5),cov_A_B=val(cab),
             nonfinite=sum(r['nonfinite'] for r in rows),I0_mean_absolute_replay_gap=mismatch.sum()/N,
             avg_replay_change_l1=val(np.mean([r['l1'] for r in rows],0)),
             avg_replay_change_l1ext=val(np.mean([r['l1ext'] for r in rows],0)))
    (ROOT/'results/v7a_windows.json').write_text(json.dumps(obj,indent=1)+'\n')
    print('signed windows',mean.round(4),'SE',err.round(4),'peak',peak.round(4))
    print('mean absolute replay gap',mismatch.sum()/N)
    print('odd',odd)
    return obj
if __name__=='__main__':
    if '--archive' in sys.argv:pack()
    assemble()
