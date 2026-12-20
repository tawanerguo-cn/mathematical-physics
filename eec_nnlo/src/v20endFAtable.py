"""Assemble the crossed 13,14 plus full mass terms through [epsilon]."""
from v20jet4 import results,colors
import json
import sympy as s

def read(name):
    return json.loads((results/name).read_text(encoding='utf8'))

def twin():
    parts={}
    for idx in (108,109,110):
        pieces={}
        for c in (0,1,2,4):
            z=read(f'v20endFAtwin_{idx}_{c}.json')
            D={k:s.sympify(v)for k,v in zip(z['powers'],z['b'][str(c)])}
            E={k:s.sympify(v)for k,v in zip(z['powers'],z['epsilon'][str(c)])}
            assert all(s.expand(E[k]-(-1)**(k%2)*D[k])==0 for k in D)
            pieces[colors[c]]=E
        parts[idx]=pieces
    total={}
    for col in colors[:5]:
        total[col]={k:s.expand(sum(p.get(col,{}).get(k,0)for p in parts.values()))for k in range(-5,2)}
    return parts,total

def dump_twin():
    rows,total=twin()
    out=dict(scope='I=(13,14,15) with J empty or (13), or I=(13,14,15,15), J empty. Fully normalized K3q;4.',
        epsilon=total,terms=rows,numeric={c:{k:str(s.N(v,32))for k,v in r.items()}for c,r in total.items()})
    (results/'v20endFAtwin.json').write_text(json.dumps(out,default=str,indent=1)+'\n',encoding='utf8')
    for c,T in total.items():print(c,T[1],s.N(T[1],12))
if __name__=='__main__':dump_twin()
