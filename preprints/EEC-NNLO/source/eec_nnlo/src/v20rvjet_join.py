"""Sum all 17 FFf families and compare independent finite-b projections."""
import sympy as s
from v20input import results
from v20rvjet_rotate import standard
from v20rvjet_line import eligible
from v20rvjet_scalar import rows
from collections import Counter
import json

def read(name):
    return json.loads((results/(name+'.json')).read_text(encoding='utf-8'))
def join():
    e=s.Symbol('e')
    tags=('line','rotate','mixed','eik')
    groups={k:read('v20rvjet_exact_'+k)for k in tags}
    numeric={k:read('v20rvjet_'+k)for k in tags}
    C=Counter()
    for col,E,N,_ in rows():
        if col!='FFf':continue
        if N==(0,3,7,15):key='eik'
        elif eligible(E,N):key='line'
        elif standard(E,N):key='rotate'
        else:
            assert N==(0,3)
            key='mixed'
        C[key]+=1
    assert C==dict(line=7,rotate=4,mixed=4,eik=2)
    powers=list(range(-6,2))
    old=read('v20end_barnes')['FFf']
    oldsum=s.expand(sum(s.sympify(old[k])for k in ('PS_virtual','SS_virtual')))
    out=dict(scope='All 17 FFf families of the bare RV contribution z^(-1+3b). A3_RV_b in b=-epsilon, K3q3_epsilon in epsilon. Full K includes PS_virtual and SS_virtual.',families=dict(C),powers=powers)
    delta={}
    for k in tags:
        prev=numeric[k]['values']
        if k=='eik':
            vals=list(map(lambda x:s.Float(x,45),prev['total']))
        else:
            vals=[sum(s.Float(prev[q]['FFf'][i],45)for q in ('connected','isolated'))for i in range(8)]
        delta[k]=[float(abs(o-s.N(s.sympify(groups[k].get(str(p),0)),45)))for p,o in zip(powers,vals)]
        assert max(delta[k])<5e-14
    out['abs_difference_vs_direct_b']=delta
    v={p:s.expand(sum(s.sympify(u.get(str(p),0))for u in groups.values()))for p in powers}
    K={p:16*(-1 if p%2 else 1)*w for p,w in v.items()}
    assert all(K[p]==0 for p in range(-6,-3))
    assert K[-3]==s.Rational(92,15) and K[-2]==s.Rational(46771,450)
    out['A3_RV_b']={p:str(w)for p,w in v.items()}
    out['K3q3_epsilon']={p:str(w)for p,w in K.items()}
    out['K3q3_epsilon_decimal']={p:str(w.evalf(78))for p,w in K.items()}
    out['K3q3_excluding_PS_SS_virtual']={p:str(s.expand(w-oldsum.coeff(e,p)))for p,w in K.items()}
    out['max_abs_difference_vs_direct_K']=max(float(abs(K[p].evalf(45)-s.Float(numeric['eik']['K3q3_epsilon']['FFf'][i],45)))for i,p in enumerate(powers))
    assert out['max_abs_difference_vs_direct_K']<1e-12
    return out
if __name__=='__main__':
    out=join()
    (results/'v20rvjet_exact_FFf.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out['families'],out['K3q3_epsilon'],out['max_abs_difference_vs_direct_K'])
