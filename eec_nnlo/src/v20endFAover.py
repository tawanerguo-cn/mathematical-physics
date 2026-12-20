"""Evaluate the Gram-IBP remainder still containing A*B*H, before dividing by B(b)."""
import json
from collections import Counter
from v20endFAang import groups,results
from v20endFAassemble import vertical,runh,formwords,exact,collect
from v20endFApoly import evaluate4
from v20endFAred import red1
from v20endFAtransport import integrate
from v20endFApoleang import canceled,raw
from v20jetdbl_over import read

index=760
def table():
    T=[]
    for (I,p,J),v in read().items():
        if I!=(7,13,15):continue
        assert not J
        T.extend((4,j,X,D,int(z.p),int(z.q))for j,X,D,z,_ in v)
    assert len(T)==405
    groups()[index]=[7,13,15],[],T
    for orient in (0,1):
        assert not raw(index,4,orient,True)
    assert not list(canceled(index,4))
    print('Gram numerator',Counter(tuple(i for i,d in enumerate(D)if d<0)for c,j,X,D,p,q in T),flush=True)
    return T
def solve():
    table()
    red1(index,4,False)
    integrate(index,4)
    for case in (0,1):
        evaluate4(index,case,4)
        vertical(index,case)
        runh(index,case)
        formwords(index,case)
        exact(index,case)
    return total()
def total():
    import sympy as sy
    out=Counter()
    for name in [f'v20endFAcore_{index}_4.json']+[f'v20endFApoleexact_{index}_{i}_4.json'for i in (0,1)]:
        V=json.loads((results/name).read_text(encoding='utf8'))
        for k,t in zip(V['powers'],V['b']):
            out[k]=sy.expand(out[k]+sy.sympify(t))
    assert all(not z.free_symbols for z in out.values())
    data=dict(scope='405 rows with I=(7,13,15) in v20jetdbl_over, numerator before division by B',
              records=405,B='(1-b)*(1-2*b)*(1-3*b)',b={j:str(z)for j,z in sorted(out.items())},
              epsilon={j:str((-1)**(j%2)*z)for j,z in sorted(out.items())})
    (results/'v20endFAover.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(data,flush=True)
    return data
if __name__=='__main__':solve()
