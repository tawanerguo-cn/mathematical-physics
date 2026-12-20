"""Z source tests. --full repeats the two complete rational reductions."""
import argparse
import json
import numpy as np
from v20edgeZ import fan,outer,exact,archive,root
from v20edgeZ_checks import algebra,angle_cases,numeric,alternate

def test_fan():
    assert algebra()
    d=json.loads(archive.read_text(encoding='utf8'))
    a,b=fan(),outer()
    assert sorted(a)==sorted(d['inner']) and sorted(b)==sorted(d['outer'])
    assert len(a)==21 and len(b)==14
    assert [v for v in a if v[1]<=0]==[[[0,0,0,0,-1],0,2,1,1]]
    assert min(row[-1] for row in a)==1 and min(min(p) for v,p in b)==1

def test_independent():
    rows=angle_cases()
    assert max(r['relative'] for r in rows)<1.e-10
    y=numeric(32,3.)
    ref=np.array(list(map(float,exact())))
    assert max(abs(y-ref))<5.e-10
    q=json.loads((root/'results/v20edgeZ_check.json').read_text(encoding='utf8'))
    assert max(map(abs,q['quadrature'][-1]['delta']))<1.e-11
    assert q['alternate']['exact']==list(map(str,exact()))

def test_periods_full():
    from v20edgeZ_period import evaluate
    r,rank=evaluate()
    assert tuple(r)==exact() and rank==[31,93,186,8]
    assert alternate()['exact']==list(map(str,r))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    test_fan();test_independent()
    if args.full:test_periods_full()
    print('Z scalar passed',exact())
