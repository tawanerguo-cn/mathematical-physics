"""Independent evaluation of the terminal logarithmic words on two
half intervals. This tests the period reduction, not the phase-space IBPs.
"""
from functools import lru_cache
import json
from flint import arb,ctx
import sympy as sy
from v20jettwin_107numbers import words as tangential
from v20rftwin_exact import project,words,top,expgen,mult,results,label,log

def verify(N=1,order=220):
    ctx.prec=280
    G=lru_cache(None)(tangential(order))
    def H(w):
        z=G(tuple(2 if x==-1 else x for x in w))
        if abs(z)<arb('1e-54'):return sy.S.Zero
        return sy.Rational(z.mid().str(56,radius=False))
    direct=top(H,5)
    P=expgen(lambda j:-(-1)**j-(-2)**j,5)
    for a in (1,2):P=mult(P,[(-a)**j for j in range(6)])
    h={k:[arb(str(sy.N(y,56)))for y in mult([8*t for t in P],z)]for k,z in direct.items()}
    counts={};errors={};values={}
    for ci in (0,1,2,3,4,6):
        key=label(N,2,ci)
        rows=json.loads((results/f'{key}_rows.json').read_text(encoding='utf-8'))['rows']
        T=project(rows,ci)
        ans=json.loads((results/f'{key}.json').read_text(encoding='utf-8'))['b']
        v=[arb(0)for _ in range(6)];m=0
        for c,n,k,w,y in words(T):
            assert c==ci
            m+=1
            if w and w[-1]>=3:w=w[:-1]+(w[-1]+1,)
            p=G(w)*arb(y)
            for i in range(6-n-len(w)):v[n+len(w)+i]+=p*h[k][i]
        exact=[arb(str(sy.N(sy.sympify(z),57)))for z in ans]
        err=max(float(abs(x-y))for x,y in zip(v,exact))
        log(ci,'unreduced',m,err)
        assert err<1e-41
        counts[ci]=m;errors[ci]=err
        values[ci]=[t.mid().str(44,radius=False)for t in v]
    doc=dict(N=N,scope='Independent two-half-interval series for terminal two-beam words, sharing rational reduction and endpoints.',
             order=order,precision_bits=ctx.prec,distinct_words=G.cache_info().currsize,contractions=counts,max_abs=errors,
             absolute_maximum=max(errors.values()),b_numbers=values)
    (results/f'v20rftwin_verify_{N}.json').write_text(json.dumps(doc,indent=1)+'\n',encoding='utf-8')
    return doc
if __name__=='__main__':verify()
