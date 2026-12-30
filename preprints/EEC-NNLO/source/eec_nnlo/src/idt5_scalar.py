"""Integer Laurent support for identical-exchange RR; only pin/hash and statistics persisted.
The kernels can be regenerated from the EERAD3 GPL archive in refs/reference.
"""
from idt5 import *
from collections import Counter
class L:
    def __init__(self,x):self.d=x
    def __add__(self,v):
        if isinstance(v,int):v=L({():v})
        return L(Counter({**self.d}) if not v.d else self.plus(v.d))
    def plus(self,y):
        r=self.d.copy()
        for m,n in y.items():r[m]=r.get(m,0)+n
        return r
    def __neg__(self):return L({k:-a for k,a in self.d.items()})
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):
        if isinstance(v,int):return L({k:a*v for k,a in self.d.items()})
        r=Counter()
        for k,a in self.d.items():
            for u,b in v.d.items():
                d=dict(k)
                for m,n in u:d[m]=d.get(m,0)+n
                r[tuple(sorted((x,y) for x,y in d.items() if y))]+=a*b
        return L(r)
    def __pow__(self,n):
        (k,v),=self.d.items()
        assert v==1
        return L({tuple((t,n*h) for t,h in k):1})
    __rmul__=__mul__
    __radd__=__add__
@lru_cache(None)
def terms(name):
    text=source()[name]['text']
    invs=set(re.findall('y[1-5]+',text))
    env={k:L({((k[1:],1),):1}) for k in invs}
    a=L({})
    for line in text.splitlines():
        if not line.startswith('wt'):continue
        expr=line.split('=')[1].strip()
        if expr=='0':continue
        assert expr.startswith('wt')
        v=eval(expr[2:].strip().lstrip('+').strip(),{'__builtins__':{}},env)
        a=a+v
    return {k:v for k,v in a.d.items() if v}
def evaluate_laurent(s,expr):
    y={f'{i}{j}':a for (i,j),a in zip(combinations(range(1,6),2),s)}
    v={}
    for k in expr:
        for l,n in k:
            if (l,n) not in v:v[l,n]=sum(y[i+j] for i,j in combinations(l,2))**n
    from math import prod
    return sum(a*prod(v[j] for j in k) for k,a in expr.items())
def run():
    from fractions import Fraction
    f=json.loads((ROOT/'results/idt5_check.json').read_text())
    rows={}
    for i,nm in enumerate(NAMES):
        d=terms(nm)
        row=dict(terms=len(d),support=sorted(set(l for k in d for l,n in k if n<0)),
         max_denom_order=max(sum(-n for l,n in k if n<0) for k in d),
         max_dots=max(sum(n for l,n in k if n>0) for k in d),
         digest=hashlib.sha256(json.dumps(sorted(d.items())).encode()).hexdigest())
        for t in [f['exact'][0],f['exact'][5],f['cdr'][1]]:
            s=list(map(Fraction,t['s']))
            assert evaluate_laurent(s,d)==evaluate(s)[i]
        rows[nm]=row
        print(nm,row,flush=True)
    (ROOT/'results/idt5_scalar.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
