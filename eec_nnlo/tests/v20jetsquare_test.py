"""Check the square families against the original group census and all three diagnostics."""
import json
import sympy as s
from v20jetsquare import groups,geometry,results

def read(suffix):
    return json.loads((results/f'v20jetsquare_{suffix}.json').read_text(encoding='utf-8'))
def test():
    d=read('answer');T=read('rows');E=read('numeric');C=read('check');F=read('third')
    assert d['powers']==list(range(-4,2)) and T['cap']==6
    rows={};couples=set()
    for i,I,J,P in groups():
        for c,b,X,D,p,q in P:
            _,a,M,k=geometry(I,J,X,D)
            assert min(M+k)>=0
            assert sum(k)<=2 if I[0]==7 else M[1]+M[2]+k[1]+k[2]<=3
            couples.add((i,c))
        rows[str(i)]=dict(I=I,J=J,count=len(P),by_color=[sum(p[0]==c for p in P)for c in range(5)])
    assert list(map(int,rows))==[47,48,49,102,103,104]
    assert rows==d['audit']==T['audit']
    assert sum(x['count']for x in rows.values())==12174 and sum(x['by_color'][3]for x in rows.values())==2622
    assert len(couples)==22
    assert couples=={(i,c)for i,c,*_ in T['rows']}=={(i,c)for i,c,_ in E['terms']}
    assert couples=={(int(i),int(c))for i,v in d['by_group_b'].items()for c in v}
    assert couples=={(x['i'],x['c'])for x in F['records']}
    for c in range(5):
        for k in range(6):
            b=sum(s.sympify(q[str(c)][k])for q in d['by_group_b'].values()if str(c)in q)
            assert s.expand(b-s.sympify(d['b'][c][k]))==0 and not b.free_symbols
            assert s.expand((-1)**k*b-s.sympify(d['epsilon'][c][k]))==0
            assert s.expand(b-sum(s.sympify(q[c][k])for q in d['by_cluster_b'].values()))==0
    assert list(map(s.sympify,d['b'][3][:3]))==[0,s.Rational(206,45),-s.Rational(223141,2700)]
    assert E['worst'][0][0]<1e-24
    assert max(x['error']for x in F['records'])<1e-12
    assert len(C['cases'])==19 and {x['i']for x in C['cases']}==set(map(int,rows))
    assert max(x['relative'][-1]for x in C['cases'])<1e-10
    print('OK: 6 disjoint groups, 12174 input terms, 22 group/color projections, 19 original-frame checks')
if __name__=='__main__':test()
