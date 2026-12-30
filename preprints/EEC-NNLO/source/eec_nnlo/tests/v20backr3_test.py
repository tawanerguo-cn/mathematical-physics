"""Regression of the partial m=3 coefficient. Never conflate C22 with C23."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_pending import *
from v20backr3_source import path

def test_coverage():
    d=combine()
    assert json.loads(json.dumps(d))==read(results/'v20backr3_pending.json')
    assert (d['families'],d['rays'],d['centers'],d['done_centers'])==(845,1931,360,337)
    assert sum(t[3]for T in plan().values()for t in T)==1172
    assert all(path(i).exists()for i in plan())
    assert all(centpath(i).exists()for i in range(23))
    assert all(dest(j).exists()for j in range(41))
    for j in completed:
        assert read(resultkey(j))['stop']==0
    assert d['complete_colors']==['FFf','Fff','S']
    Y={(c,n,j):v for c,n,j,v in d['E_log1_complete_colors']}
    assert [Y[c,0,-2]for c in d['complete_colors']]==['-17/18','8/9','-3/16']
    # Check the colour support directly on the compressed mixed scalar table.
    count=Counter()
    with gzip.open(spath(11),'rt',encoding='utf8')as f:
        for line in f:count[int(line[1])]+=1
    assert set(count)=={0,1,2,4}and sum(count.values())==321038
    assert all(sha256((results/p['file']).read_bytes()).hexdigest()==p['sha256']
               for p in d['G11']['checkpoints_excluded'])

if __name__=='__main__':
    test_coverage()
    print('m3 j1: 337/360 central faces, all D, three complete colours')
