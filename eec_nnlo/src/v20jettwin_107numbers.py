"""Tangential word constants from two convergent series on [0,1/2]."""
from collections import Counter,defaultdict
from functools import lru_cache
from time import perf_counter
from flint import arb,ctx,fmpq
from v20input import results
import json,gzip
import sympy as sy

def words(N):
    @lru_cache(None)
    def seq(rev,w):
        if not w:return [arb(1)]+[arb(0)]*N
        tail=seq(rev,w[1:])
        # The reversed forms include the sign from t=1-u.
        a=w[0]
        if a==int(rev):
            assert tail[0]==0
            return [arb(0)]+[tail[n]/n for n in range(1,N+1)]
        if not rev:
            g={1:(-1,0,1,-1,0),2:(1,0,1,1,0),3:(1,2,1,1,1),
               4:(1,0,1,1,1),5:(0,1,1,1,1)}[a]
        else:
            g={0:(-1,0,1,-1,0),2:(-1,0,2,-1,0),3:(-3,2,3,-3,1),
               4:(-1,0,3,-3,1),5:(-1,1,3,-3,1)}[a]
        p,q,A,B,C=g
        x=y=u=arb(0)
        L=[arb(0)]
        for j in range(N):
            v=(2*p*tail[j]+q*u-2*B*x-C*y)/(4*A)
            y,x,u=x,v,tail[j]
            L.append(v/(j+1))
        return L
    @lru_cache(None)
    def half(rev,w):
        if not w:return arb(1)
        if w[-1]!=int(rev):return sum(seq(rev,w),arb(0))
        if set(w)=={int(rev)}:
            from math import factorial
            return (-arb(2).log())**len(w)/factorial(len(w))
        T=w[:-1]
        C=Counter(T[:i]+(int(rev),)+T[i:]for i in range(len(w)))
        b=C.pop(w)
        return (-arb(2).log()*half(rev,T)-sum((n*half(rev,x)for x,n in C.items()),arb(0)))/b
    def G(w):
        return sum(((-1)**i*half(True,w[:i][::-1])*half(False,w[i:])for i in range(len(w)+1)),arb(0))
    return G
def symbol(s):
    if s.startswith('W'):
        w=list(map(int,s[1:]))
        if w[-1]>=3:w[-1]+=1
        return tuple(w)
    if s.startswith('G'):return tuple(2 if i=='M'else int(i)for i in s[1:])
    raise ValueError(s)
def evaluate(N=325,prec=365):
    import re
    ctx.prec=prec
    tic=perf_counter()
    d=json.loads((results/'v20jettwin_107_exact.json').read_text(encoding='utf8'))
    symbols={s for v in d['b'].values()for t in v for s in re.findall(r'\b[WG][0-9M]+\b',t)}
    G=words(N);vals={s:G(symbol(s))for s in sorted(symbols)}
    assert abs(G((0,1))+arb.pi()**2/6)<arb('1e-72') if N>=265 else True
    print('periods',len(vals),round(perf_counter()-tic,3),flush=True)
    def parse(t):
        # SymPy parses pure integer fractions exactly.
        if t.is_Rational:return arb(int(t.p))/int(t.q)
        if t.is_Add:return sum((parse(e)for e in t.args),arb(0))
        if t.is_Mul:
            y=arb(1)
            for f in t.args:y*=parse(f)
            return y
        if t.is_Pow:return parse(t.base)**int(t.exp)
        if t==sy.pi:return arb.pi()
        if t==sy.log(2):return arb(2).log()
        if t.func==sy.zeta:return arb(int(t.args[0])).zeta()
        return vals[str(t)]
    def parse_sum(s):
        # split into addends before calling sympify to bound recursion
        return sum((parse(sy.sympify(t))for t in s.replace(' - ',' + -').split(' + ')),arb(0))
    out={}
    for c,U in d['b'].items():
        out[c]=[parse_sum(t)for t in U]
        print('result',c,[str(x.mid().str(22,radius=False))for x in out[c]],round(perf_counter()-tic,3),flush=True)
    return d,out,vals
def test_words(N=260):
    from v20jettwin_107exact import top,expgen,mult
    tic=perf_counter();ctx.prec=320
    G=lru_cache(None)(words(N))
    def H(w):
        z=G(tuple(2 if x==-1 else x for x in w))
        if abs(z)<arb('1e-65'):return sy.S.Zero
        return sy.Rational(z.mid().str(66,radius=False))
    boundary=top(H,6)
    v=expgen(lambda j:-(-1)**j-(-2)**j,6)
    for a in (1,2):v=mult(v,[(-a)**j for j in range(7)])
    h={k:[arb(str(sy.N(y,66)))for y in mult([8*t for t in v],z)]for k,z in boundary.items()}
    out=defaultdict(lambda:[arb(0)for _ in range(7)])
    with gzip.open(results/'v20jettwin_107_words.json.gz','rt',encoding='utf-8')as f:
        table=json.load(f)
    for c,n,key,w,y in table:
        if w and w[-1]>=3:w[-1]+=1
        x=G(tuple(w))*arb(fmpq(y))
        for i in range(7-n-len(w)):out[str(c)][n+len(w)+i]+=x*h[tuple(key)][i]
    print('unreduced words',len(table),G.cache_info(),round(perf_counter()-tic,2),flush=True)
    return out
def run():
    d,L,W=evaluate()
    assert not W
    T=test_words()
    v=max(float(abs(x-y))for c in L for x,y in zip(L[c],T[c]))
    print('max absolute drift',v)
    d['b_numbers']={c:[x.mid().str(60,radius=False)for x in U]for c,U in L.items()}
    d.pop('words')
    d['series_check']=dict(n=260,absolute_drift=v,
       b={c:[x.mid().str(50,radius=False)for x in V]for c,V in T.items()})
    (results/'v20jettwin_107_answer.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
