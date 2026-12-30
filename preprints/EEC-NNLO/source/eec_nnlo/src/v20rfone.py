"""Combine the no-W tree subfamilies of the N=1 coefficient z^(3 b)."""
from v20rfone_data import *
from v20input import colors
import sympy as sy
def load(name):
    return json.loads((results/f'v20rfone_{name}.json').read_text(encoding='utf8'))
def dump(name,data):
    out=results/f'v20rfone_{name}.json'
    tmp=out.with_suffix('.new')
    tmp.write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
    os.replace(tmp,out)
def combine(parts):
    rows={c:[sy.S.Zero]*6 for c in colors}
    for name,h in parts.items():
        assert h['powers']==list(range(-5,1))
        for c,t in h['b'].items():
            z=rows[colors[int(c)]]
            for j,v in enumerate(t):z[j]+=sy.sympify(v)
    return {c:list(map(sy.expand,z))for c,z in rows.items()}
def archive():
    parts={k:load(k)for k in ('pair','contact','native_triple')}
    K=combine(parts)
    assert not any(x.free_symbols for t in K.values()for x in t)
    count=Counter();table=[]
    for i,I,J,P in source():
        count[I]+=len(P)
        table.append(dict(id=i,I=I,J=J,rows=len(P),by_color=dict(Counter(r[0]for r in P))))
    assert count[()]==sum(t[-1]for t in parts['pair']['counts'])
    assert count[(7,)]+count[(7,7)]==sum(parts['contact']['counts'].values())
    assert count[(13,)]+count[(13,13)]==sum(t[-1]for t in parts['native_triple']['counts'])
    def dec(x):return [str(v.evalf(36))for v in x]
    R=dict(scope='native RR z^(3 b), I empty/7/13/77/1313 only; Q^(-rho) contact counted once; no IBP descendants',
           N=1,colors=colors,powers=list(range(-5,1)),units='K including the full 8 exp(-3 gamma b)/(h Gamma(h)^3). Spectrum = K/16',
           records={str(I):count[I]for I in masks},input_groups=table,
           source_by_sector={key:v['b']for key,v in parts.items()},
           b=K,K_b=K,numeric={c:dec(v)for c,v in K.items()},
           spectrum_b={c:[x/16 for x in row]for c,row in K.items()},
           epsilon={c:[x*(-1 if (j-5)%2 else 1)for j,x in enumerate(row)]for c,row in K.items()})
    dump('answer',R)
    for c,v in K.items():print(c,' '.join('%.8g'%float(x)for x in v))
    print(dict(count))
    return R
if __name__=='__main__':archive()

