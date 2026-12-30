"""Exact reduction of alternating multiple zeta values by shuffle, stuffle and duality."""
from collections import Counter
from itertools import product
from functools import lru_cache
from moments_ggg_weight import ROOT,shuffle
import json,sympy as s

def words(n):
    return [w for w in product((-1,0,1),repeat=n) if w[0]!=1 and w[-1]]

def indices(w):
    out=[]
    b=1; n=1
    for a in w:
        if a:
            out.append((n,b*a));b=a;n=1
        else:n+=1
    return tuple(out)
def letters(t):
    w=[]; b=1
    for i,p in t:
        b*=p;w.extend([0]*(i-1)+[b])
    return tuple(w)

@lru_cache(None)
def stuff(t,u):
    if not t:return {u:1}
    if not u:return {t:1}
    M=Counter()
    for a,b in stuff(t[1:],u).items():M[(t[0],)+a]+=b
    for a,b in stuff(t,u[1:]).items():M[(u[0],)+a]+=b
    v=(t[0][0]+u[0][0],t[0][1]*u[0][1])
    for a,b in stuff(t[1:],u[1:]).items():M[(v,)+a]-=b
    return M

def generate(n,known):
    W=words(n)
    eqs=[]
    def add(lhs,rhs=0):
        eqs.append((dict(lhs),rhs))
    for i in range(1,n//2+1):
        for w in words(i):
            for t in words(n-i):
                if i*2==n and t<w:continue
                val=known[w]*known[t]
                add(shuffle(t,w),val)
                add({letters(u):f for u,f in stuff(indices(t),indices(w)).items()},val)
    for w in words(n-1):
        mix=Counter(shuffle((1,),w))
        mix.subtract({letters(u):f for u,f in stuff(indices(w),((1,1),)).items()})
        add(mix)
    flips={0:{1:1,-1:-1},1:{0:1,-1:-1},-1:{-1:-1}}
    for w in W:
        m=Counter({w:1})
        for t in product(*(flips[a] for a in w[::-1])):
            m[t]-=(-1)**n*s.prod(flips[a][b] for a,b in zip(w[::-1],t))
        add(m)
        if -1 not in w:
            m=Counter({w:s.Rational(1,2**w.count(0))})
            for t in product(*[(1,-1) if b else (0,) for b in w]):m[t]-=1
            add(m)
    add({(0,)*(n-1)+(1,):1},-s.zeta(n))
    if n>=4:
        add({t+(-1,):(-1)**t.count(-1) for t in product((0,-1),repeat=n-1)},s.polylog(n,s.Rational(1,2)))
    # Separate monomials on the right-hand side, eliminate over Q only.
    basis={}
    labels={w:i for i,w in enumerate(W)}
    entries={}
    for i,(row,val) in enumerate(eqs):
        for w,c in row.items():
            if c:entries[i,labels[w]]=c
        for term in s.Add.make_args(s.expand(val)):
            if term:
                c,b=term.as_coeff_Mul()
                if b not in basis:basis[b]=len(basis)+len(W)
                entries[i,basis[b]]=c
    mat=s.MutableSparseMatrix(len(eqs),len(W)+len(basis),entries)
    reduced,pivots=mat.rref()
    print(n,len(eqs),len(W),len(pivots),flush=True)
    assert all(j<len(W) for j in pivots)
    for j,w in enumerate(W):
        if j not in pivots:known[w]=s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w))
    for i,j in enumerate(pivots):
        known[W[j]]=s.expand(sum(reduced[i,u]*t for t,u in basis.items())
            -sum(reduced[i,u]*known[w] for u,w in enumerate(W) if u not in pivots))

def run():
    known={(-1,):s.log(2)}
    for i in range(2,6):generate(i,known)
    repl={s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}
    obj=json.loads((ROOT/'results/moments_singlet.json').read_text())
    val=s.expand(s.sympify(obj['V0_over_kappa']).xreplace(repl))
    print(val,val.evalf(45),flush=True)
    assert not val.free_symbols and abs(s.N(val-s.Rational(obj['digits_recheck']),54))<s.Rational(1,10**52)
    data=dict(V0_over_kappa=str(val),decimal=str(val.evalf(85)))
    (ROOT/'results/moments_singlet_reduced.json').write_text(json.dumps(data,indent=2))
if __name__=='__main__':run()
