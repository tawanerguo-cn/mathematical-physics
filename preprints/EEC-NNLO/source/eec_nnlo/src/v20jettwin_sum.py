"""Disjoint sum of K3q;4 groups 105,106,107."""
from v20jettwin_ang import group,results
import sympy as s
import json
def run():
    table={};audit={}
    total=[[s.S.Zero]*7 for _ in range(5)]
    for i in (105,106,107):
        J,T=group(i)
        a=json.loads((results/f'v20jettwin_{i}_answer.json').read_text(encoding='utf8'))
        assert a['index']==i and a['I']==[13,14] and J==a['J']
        assert sorted(map(int,a['b']))==sorted(set(r[0]for r in T))
        audit[i]=dict(I=[13,14],J=J,count=len(T),by_color=[sum(t[0]==c for t in T)for c in range(5)])
        table[i]={}
        for c,row in a['b'].items():
            V=[s.S.Zero]*(7-len(row))+list(map(s.sympify,row))
            assert len(V)==7 and not any(v.free_symbols for v in V)
            table[i][int(c)]=V
            for j,v in enumerate(V):total[int(c)][j]+=v
    total=[[s.expand(x)for x in row]for row in total]
    d=dict(scope='K3q;4 I=13,14 only. All physical rows, global normalization included.',
           colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-5,2)),
           b=total,b_numbers=[[str(s.N(x,36))for x in row]for row in total],
           epsilon=[[(-1)**(j+1)*v for j,v in enumerate(row)]for row in total],
           by_group_b=table,audit=audit)
    (results/'v20jettwin_answer.json').write_text(json.dumps(d,indent=1,default=str)+'\n',encoding='utf-8')
    for c,row in enumerate(total):print(c,[str(s.N(x,9))for x in row])
if __name__=='__main__':run()
