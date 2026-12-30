"""Validate exact source IDs and combine supplementary simplex and forest evaluations."""
import json
import sys
import v20jthirteen as driver
from v20jetF13_jr import jobs0
from collections import Counter

def supplement(G,c):
    name=driver.LABELS[c]
    p=driver.results/f'v20jetF13_jr_{name}.json'
    rows=json.loads(p.read_text(encoding='utf8'))["rows"]
    V={driver.rowkey(r):r for r in rows}
    assert len(V)==len(rows)
    assert set(V)=={k for k in jobs0.values() if c in G[k]}
    for k,r in V.items():
        raw=G[k][c]
        assert r["count"]==len(raw)
        assert {z[-1] for z in raw}=={r['id']}
        assert len(r['forest'])==len(r['audit'])>0
        assert all(t['rays'] and t['unregulated']==[] for t in r['audit'])
    return V


def merge(commit=False):
    G=driver.groups()
    counts=Counter()
    remain=[]
    for c in range(3):
        B=driver.load(c)
        extra=supplement(G,c)
        for k,v in extra.items():
            if k in B:
                assert B[k]==v
            else:B[k]=v
        for k,r in B.items():
            raw=G[k][c]
            assert r["count"]==len(raw)
            assert {z[-1] for z in raw}=={r['id']}
            counts[c]+=r['count']
        expected={k for k in G if c in G[k]}
        remain.extend((c,k,len(G[k][c]))for k in sorted(expected-set(B)))
        print(c,len(B),counts[c],"including",sum(v["count"]for v in extra.values()),flush=True)
        if commit:
            driver.write(c,B,expected,True)
    s0=dict(complete=not remain,missing=remain,rows_left=sum(z for _,_,z in remain),covered=sum(counts.values()))
    assert s0['covered']+s0['rows_left']==23410
    print(s0['covered'],s0['rows_left'],sorted(set(k for c,k,n in remain)))
    if commit:driver.STATUS.write_text(json.dumps(s0,indent=2)+'\n',encoding='utf-8')
    return s0


if __name__=='__main__':
    merge('--write'in sys.argv)
