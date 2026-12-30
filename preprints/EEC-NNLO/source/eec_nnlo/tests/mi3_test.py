"""Fast regression for the labelled PG graph cluster. Run with PYTHONPATH=build/lib:src."""
from mi3_eval import exact,poles,tab,mp,json,ROOT
from mi3_reduce import weights
from mi3_direct import direct_z
from mi3_trace import load,DIA,raw
from mi3_project import collect,FILE

def test_mi3():
    mp.mp.dps=40
    def read(name):return json.loads((ROOT/'results'/('mi3_'+name+'.json')).read_text())
    projected=json.loads(FILE.read_text())['pairs']
    assert sum(map(len,projected.values()))==25359
    rows=load()
    assert len(rows)==36 and sum(map(len,rows.values()))==8160
    for a,b in [('A2','T1'),('SL','SR'),('T2','T3')]:
        k=a+'_'+b
        assert raw(a,b)=={(pw,tuple(ds)):n for pw,ds,n in rows[k]}
        projected_k=collect(rows[k],DIA[a][-1]+DIA[b][-1])
        assert projected[k]==[list(t) for t in projected_k]
    assert sum(map(len,tab()['pairs'].values()))==118
    assert sum(map(len,tab()['groups'].values()))==18
    assert len(read('canonical')['factors'])==8
    assert len(read('de')['transforms'])==6
    assert max(max(d['scaled_error'].values()) for d in read('direct'))<1e-11
    # New held-out point for the direct phase-space check
    z=.375
    test=direct_z(z,8,14)
    ref=exact(-2,z,'pairs')
    r=max(abs(test[k]-v) for k,v in ref.items())/max(map(abs,ref.values()))
    assert r<1e-11,r
    print('D8 held-out point',z,'max norm residual',mp.nstr(r,7))
    p=poles('.5')
    q=poles('.5','pairs')
    for i,k in enumerate(('P','S','CA')):
        for j,v in enumerate(p[k]):
            alt=sum(vals[j]*weights(key)[i] for key,vals in q.items())/4
            assert abs(alt-v)<mp.mpf('1e-29')
            assert abs(v-mp.mpf(read('values')['entries']['0.5']['terms'][k][j]))<mp.mpf('1e-22')
    extra=read('extra')
    assert len(extra['pairs'])==34 and sum(map(len,extra['pairs'].values()))==68
    assert sum(sum(t['lengths'].values()) for t in extra['cases'].values())==12998
    check=read('extra_check')
    assert len(check)==9 and all(len(g['scaled_error'])==70 for g in check)
    assert max(max(g['scaled_error'].values()) for g in check)<1e-11
    q=poles('.5',table=extra)
    for k,v in q.items():
        assert abs(v[-1]-mp.mpf(read('extra_values')['0.5']['terms'][k][-1]))<mp.mpf('1e-22')
    print('trace, projection, dimensions, Laurent tables and color combinations OK')
if __name__=='__main__':test_mi3()
