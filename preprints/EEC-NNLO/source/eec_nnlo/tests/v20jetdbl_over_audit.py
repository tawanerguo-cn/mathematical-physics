"""Look for rows with the same Gamma coefficients as a Laurent discrepancy."""
import json,re
from pathlib import Path
import sympy as q
from functools import lru_cache
d=Path(__file__).resolve().parents[1]/'results'
@lru_cache(None)
def expr(s):
    if not re.fullmatch(r'[0-9 \+\*()/\-piazet\.]+',s):raise TypeError()
    return q.expand(q.sympify(s))
def examine(t,key):
    if isinstance(t,list):
        for i,z in enumerate(t):yield from examine(z,key+(i,))
    if not isinstance(t,dict):return
    if '-3'in t and '-1'in t and '0'in t:
        yield t,key
    for k,z in t.items():
        if isinstance(z,list)and 'powers'in t and len(z)==len(t['powers']) and ('b'in k or k in ['FAf','values','epsilon']):
            yield {str(i):v for i,v in zip(t['powers'],z)},key+(k,)
        if isinstance(z,(dict,list)):yield from examine(z,key+(k,))
def main():
    seen=set();stats={}
    for f in sorted(d.glob('v20*.json')):
        if f.stat().st_size>1000000:continue
        try:s=f.read_text(encoding='utf8')
        except:continue
        if 'zeta(3)'not in s or 'pi**2'not in s:continue
        try:data=json.loads(s)
        except:continue
        for T,Y in examine(data,(f.name,)):
            try:
                A,B,C,D=(expr(str(T[str(i)]))for i in range(-3,1))
                if not A or not A.is_Rational or not B.is_Rational:continue
                u=C.coeff(q.pi,2)/A
                v=D.coeff(q.zeta(3))/A
                if u!=-q.Rational(17,4)or D.coeff(q.pi,2)!=u*B:continue
                if (A,B,C,D)in seen:continue
                seen.add((A,B,C,D))
                stats[v]=stats.get(v,0)+1
                if abs(v)==227 or A in [q.Rational(9,20),-q.Rational(9,20)]or 'cycle'in f.name:
                    print(Y,A,B,v,flush=True)
            except Exception:pass
    print(stats)
if __name__=='__main__':main()

