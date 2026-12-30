"""Disjoint source selection and signed K3q;4 coefficient vector for FAf."""
from v20jbeam import data,results,json,s

def load(name):
    return json.loads((results/f'{name}.json').read_text(encoding='utf8'))

def combine():
    powers=list(range(-5,2));rows=[]
    cross=load('v20jbeam_cross')
    for p,file in [((0,2),'v20jbeam'),((0,2,3),'v20jbeam3')]:
        src=load(file)
        block=[]
        for (I,P,J),q in data(p).items():
            idx,={t[-1]for t in q}
            name=str(idx)
            a=dict(zip(src['powers'],src['by_group_b'][name]))
            b=[s.sympify(a.get(j,0))for j in powers]
            assert not any(v.has(s.log,s.polylog) or v.free_symbols for v in b)
            assert len(q)==src['records'][name]
            if len(P)==2:assert b==list(map(s.sympify,cross['compared'][name]))
            rows.append(dict(id=idx,I=I,edges=P,J=J,count=len(q),b=dict(zip(powers,b))))
            block.append(b)
        expected=[s.sympify(x)for x in src['b']]
        assert [s.expand(sum(v)) for v in zip(*block)]==[s.S.Zero]*(7-len(expected))+expected
    assert len(rows)==7 and len({(r['id'],r['edges'])for r in rows})==7
    count=sum(r['count']for r in rows);assert count==245
    b=[s.expand(sum(r['b'][j] for r in rows))for j in powers]
    eps=[-x if j%2 else x for j,x in zip(powers,b)]
    assert b[:3]==[0,0,0]
    return dict(scope='K3q;4 only, FAf: I=7,15^k and edges (0,2) or (0,2,3) including all J. Full prefactor included.',
                powers=powers,rows=rows,total=dict(count=count,b=b,epsilon=eps,values=[str(s.N(v,38))for v in eps]))

if __name__=='__main__':
    out=combine()
    (results/'v20jbeam_total.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    print(out['total'])
