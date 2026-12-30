"""Exact hard limits and independent nonabelian spin/color matrices."""
from v11col import read,trace4,root,json,decomp,operator
from v11colface import check,softcheck
from v11colcheck import run
def test_v11col():
    ref=json.loads((root/'results/v11col.json').read_text())
    t=read()
    assert t=={k:{E:p for E,p in r.items()if p}for k,r in trace4().items()}
    assert check(t)==ref['split'] and softcheck(t)==ref['soft4']
    assert decomp()==ref['nested']
    for src,r in ref['operators'].items():
        for i,v in enumerate(r):
            assert v=={c:{k:str(w)for k,w in cu.items()}for c,cu in operator(src,i).items()}
    assert sum(x[0] for x in ref['single_soft'].values())==796
    assert max(x[-1]for x in run())<1.e-11
    print('v11 color operators, nested limits and SU(N) physical matrix checks passed')
if __name__=='__main__':test_v11col()
