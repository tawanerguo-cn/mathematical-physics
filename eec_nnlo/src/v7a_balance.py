"""A paired sensitivity check by deterministic-mixture importance sampling."""
from v7a_window_table import ARC,ARCHIVE,ROOT,SPECS,np,json,gzip,sys
DEST=ROOT/'data/v7a_balance.jsonl.gz'
def archive():
    log=[]
    for m,s,n in SPECS:
        raw=(ROOT/f'build/v7a/wtable_{m//100+3}_{s}.jsonl').read_bytes().splitlines(keepends=True)
        assert len(raw)==n
        log+=raw
    DEST.write_bytes(gzip.compress(b''.join(log),mtime=0))
def read(path):
    return [json.loads(t) for t in gzip.decompress(path.read_bytes()).splitlines()]
def run():
    scalar,old,new=map(read,[ARCHIVE,ARC,DEST])
    assert [r['seed'] for r in scalar]==[r['seed'] for r in old]==[r['seed'] for r in new]
    x=np.array([r['shells'] for r in old])
    x[:,:,0]=np.array([r['rows'] for r in scalar])[:,5:,1]
    y=np.array([r['shells'] for r in new])
    assert x.shape==y.shape==(208,4,10)
    assert np.isfinite(y).all()
    def statistics(z):
        n=len(z)
        C=sum(len(t)*np.cov(t.T) for t in (z[:48],z[48:112],z[112:]))/n**2
        return dict(mean=z.mean(0).tolist(),se=np.sqrt(np.diag(C)).tolist(),cov=C.tolist())
    prev=json.loads((ROOT/'results/v7a_windows.json').read_text())
    xo,yo=map(lambda r:r.sum(1),(x,y))
    np.testing.assert_allclose(statistics(xo)['cov'],prev['cov_delta'])
    obj=dict(labels=prev['labels'],weights=[48,64,96],N=len(y),quad=sum(r['quad'] for r in new),
        common=statistics(yo),paired_difference=statistics(yo-xo),I0_by_shell=statistics(y[:,:,0]),
        largest=np.max([np.array(r['peak'])/len(y) for r in new],axis=0).tolist(),
        avg_replay_change_l1ext=np.mean([r['l1ext'] for r in new],axis=0).tolist(),
        same_coordinates_as='v7a_windows.json')
    (ROOT/'results/v7a_balance.json').write_text(json.dumps(obj,indent=1)+'\n')
    for k in ('common','paired_difference','I0_by_shell'):print(k,np.round(obj[k]['mean'],4),np.round(obj[k]['se'],4))
    print('largest',np.round(obj['largest'],5))
if __name__=='__main__':
    if '--archive' in sys.argv:archive()
    run()
