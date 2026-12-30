"""Convergent split-interval evaluation of the remaining Euler words."""
from v20jetone_exact import word_numeric
from moments_euler import shuffle
from mpmath import mp
import sympy as s
from functools import lru_cache
import json
from v20input import results
from math import factorial
@lru_cache(None)
def middle(w,n):
    if not w:return mp.one
    if w==(1,)or w==(0,):return mp.zero
    if w[0]==1:t=shuffle((1,),w[1:])
    elif w[-1]==0:t=shuffle(w[:-1],(0,))
    else:return word_numeric(w,n)
    return -mp.fsum([q*middle(u,n)for u,q in t.items()if u!=w])/t[w]
@lru_cache(None)
def mix(w,n):
    z=len(w);terms=[];l2=mp.log(2)
    for p in range(z+1):
        if any(i!=1 for i in w[:p]):break
        for h in range(p,z+1):
            if any(i!=-1 for i in w[h:]):continue
            coeff=l2**p*(-l2)**(z-h)/(factorial(p)*factorial(z-h))
            for k in range(p,h+1):
                left=middle(w[p:k],n)
                for r in range(k,h+1,2):
                    if any(i!=0 for i in w[k:r]):break
                    right=middle(tuple(-i for i in w[r:h][::-1]),n)*(-1)**(h-r)
                    arc=(-1)**((r-k)//2)*mp.pi**(r-k)/factorial(r-k)
                    terms.append(left*coeff*arc*right)
    return mp.fsum(terms)
def evalx(x,n):
    if x.startswith('Gx'):
        return mix(tuple({'0':-1,'1':1,'H':0,'M':-3}[t]for t in x[2:]),n)
    assert x.startswith('G')
    return middle(tuple(-1 if t=='M'else int(t)for t in x[1:]),n)

def compute(det=0):
    mp.dps=76
    data=json.loads((results/f'v20jric_last_det{det}.json').read_text(encoding='utf8'))
    vals=[s.sympify(data[str(k)])for k in range(-6,2)]
    syms=sorted(set().union(*(v.free_symbols for v in vals)),key=str)
    print('letters',list(map(str,syms))[:20],len(syms),flush=True)
    moments={}
    for q in syms:
        a=evalx(str(q),295)
        b=evalx(str(q),245)
        assert abs(a-b)<mp.mpf('1e-65'),(q,a,b)
        moments[q]=s.Float(str(a),72)
    numbers=[str(s.N(v.subs(moments),40))for v in vals]
    print(numbers)
    obj=dict(det=det,scope='FAA extra, i1 only, before factor 16',powers=list(range(-6,2)),
             euler={str(x):str(v)for x,v in moments.items()},numbers=numbers)
    (results/f'v20jric_last_det{det}_numeric.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':compute()
