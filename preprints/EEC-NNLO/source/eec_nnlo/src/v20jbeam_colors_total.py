"""Join the disjoint FFF, FFA, FAA source groups and enforce exact consistency."""
from v20jbeam_colors import *

def table(suffix):
    return json.loads((results/f'v20jbeam_{suffix}.json').read_text(encoding='utf8'))

def combine():
    powers=list(range(-5,2))
    rows=[]
    for edge in ('02','023','012'):
        obj=table(edge)
        assert obj['powers']==powers
        rows+=obj['rows']
    key=lambda r:(r['col'],r['id'],tuple(r['I']),tuple(r['edges']),tuple(r['J']))
    counts={(c,i,I,p,J):len(q)for c,i,I,p,J,q in source()}
    assert len(rows)==len(counts)==36 and {key(r):r['count']for r in rows}==counts
    cross=table('move_check')['b']
    rows.sort(key=key)
    totals={}
    for c,name in enumerate(names):
        N0=0
        v=[s.S.Zero]*7
        for row in rows:
            if row['col']!=c:continue
            assert name==row['name']
            q=[s.sympify(row['b'][str(z)])for z in powers]
            assert not any(x.has(s.log,s.polylog) or x.free_symbols for x in q)
            assert list(map(s.sympify,row['epsilon']))==[(-1 if j%2 else 1)*w for j,w in zip(powers,q)]
            if row['edges']==[0,2] and row['id']==72:assert q==list(map(s.sympify,cross[str(c)]))
            v=[s.expand(x+y)for x,y in zip(v,q)]
            N0+=row['count']
        eps=[(-1 if j%2 else 1)*w for j,w in zip(powers,v)]
        totals[name]=dict(count=N0,b=v,epsilon=eps,values=[str(s.N(x,35))for x in eps])
    assert sum(v['count']for v in totals.values())==2033
    return dict(scope='K3q;4 FFF FFA FAA, I=(7,15^k), 1<=k<=2, edges (0,2), (0,2,3), (0,1,2), any J. Full prefactor included.',
                powers=powers,rows=rows,total=totals)

if __name__=='__main__':
    out=combine()
    (results/'v20jbeam_colors.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    for k,v in out['total'].items():print(k,v['count'],v['epsilon'])
