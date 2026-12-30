"""The simultaneous FAf subtable is proportional before all integrations."""
from v20jetF import results,series
from fractions import Fraction
from collections import Counter
import sympy as s
import json

def relation():
    out={}
    for I,J,T in series():
        if I not in ([15],[15,15]):continue
        rows={c:{(b,tuple(X),tuple(D)):Fraction(p,q) for k,b,X,D,p,q in T if k==c}
              for c in (3,4)}
        if not rows[4]:continue
        assert I==[15] and J in ([7],[13])
        assert rows[4].keys()==rows[3].keys()
        assert all(v==-2*rows[4][k] for k,v in rows[3].items())
        out[tuple(J)]=len(rows[4])
    assert out=={(7,):96,(13,):96}
    return out

def run():
    cross=relation()
    data=json.loads((results/'v20jetF.json').read_text(encoding='utf8'))
    rows=[r for r in data['combined'] if isinstance(r['J'],list) and tuple(r['J']) in cross]
    V=[s.expand(-sum(map(s.sympify,col))/2)for col in zip(*(r['epsilon'] for r in rows))]
    print(V)
    out=dict(scope='K3q;4 FAf. All I=(15,) and (15,15) rows. There is no nonzero FAf row at I=(15,15).',
             record_counts=[[k,n] for k,n in cross.items()],factor_to_FFf='-1/2 for the same I,J',
             powers=data['powers'],epsilon=list(map(str,V)),numeric=[str(s.N(q,40))for q in V],
             b=[str(t*(-1)**((5+j)%2))for j,t in enumerate(V)])
    (results/'v20jetF_cross.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
