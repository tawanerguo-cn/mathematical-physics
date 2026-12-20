"""Period reductions for the logarithmic box system on the physical real path."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_boxeval import *
from v20jetone_exact import periods
from itertools import product
common=combine(norm()[1],tuple((-1)**n+2-2**n for n in range(2,7)))
@cache
def euler5():return periods(5)
@cache
def half(w,rev):
    A={0:(0,-1),1:(-1,),4:(1,-1)}
    if rev:A[0],A[1]=A[1],A[0]
    e=euler5();v=sp.S.Zero
    for u in product(*(A[i]for i in w)):
        v+=(-1)**(u.count(-1)+int(rev)*len(w))*e(u[::-1]if rev else u)
    return sp.expand(v)
@cache
def period(w):
    if set(w).issubset((0,1)):return hpl(5)(w)
    if set(w).issubset((0,1,4)):
        return sp.expand(sum(half(w[:j],True)*half(w[j:],False)for j in range(len(w)+1)))
    if set(w).issubset((0,1,2)):return euler5()(tuple(-1 if i==2 else i for i in w))
    if set(w).issubset((0,1,3)):return (-1)**len(w)*euler5()(tuple(-1 if i==3 else 1-i for i in w[::-1]))
    if w[0]==5 and (set(w[1:]).issubset((0,))or set(w[1:]).issubset((1,))):
        n=len(w)-1
        if not n:return sp.S.Zero
        return (1-2*w[1])*(sp.Rational(1,3**n)-1)*(-1)**n*(1-sp.Rational(1,2**n))*sp.zeta(n+1)
    return sp.Symbol('B'+''.join(map(str,w)))
def collapse(T):
    Z=mz(5)
    out=defaultdict(lambda:sp.S.Zero)
    for (c,k,l,m,w),q in T.items():
        p=period(w)*Z.basis[m]*sp.Rational(int(q.p),int(q.q))
        if not p:continue
        for j in range(6-k):
            if reg(common)[j]:out[c,k+j-5,l]+=p*reg(common)[j]
    return {k:sp.expand(v)for k,v in out.items() if sp.expand(v)}
def main(n=''):
    T=loadwords(n);out=collapse(T)
    rows=[[*k,str(v)]for k,v in sorted(out.items())]
    print('total',len(rows),'periods',sorted({str(s)for v in out.values()for s in v.free_symbols}),flush=True)
    print(rows,flush=True)
    tab=dict(scope='X+Y collinear one-mass boxes, q=chi+1, incl norm/(b q), without pinches',terms=rows)
    (results/f'v20backr1t_box{n}.json').write_text(json.dumps(tab,indent=1),encoding='utf8')
if __name__=='__main__':
    import sys
    main(sys.argv[1]if len(sys.argv)>1 else '')
