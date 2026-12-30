"""Tree gamma* -> q qbar ggg, Abelian C_F^3 projection, conventional D-dimensional sum."""
from itertools import permutations,combinations,combinations_with_replacement
from collections import Counter
from functools import lru_cache
from math import prod
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
FILE=ROOT/'results/abel5_kernel.json'
ORDERS=list(permutations((0,4,8,16)))
PAIRS=list(combinations([1,2,4,8,16],2))
SLOTS=[i+g for i in (1,2) for g in (4,8,16)]
def chain(order):
    den=[(1+sum(order[:i]) if 0 not in order[:i] else 2+sum(order[i:])) for i in range(1,4)]
    return den,(-1)**(3-order.index(0))
def relative(i,j):
    return tuple(ORDERS[i].index(k) for k in ORDERS[j][::-1])
@lru_cache(None)
def dots(i,j):
    return tuple(int(bool(i&a and j&b))+int(bool(i&b and j&a)) for a,b in PAIRS)
def pair(word):
    if not word:yield 1,();return
    for j in range(1,len(word)):
        for c,u in pair(word[1:j]+word[j+1:]):
            yield c*(-1)**(j-1),((word[0],word[j]),)+u
def kernel(rel):
    # 0..7 slash symbols, 8..11 photon/gluon Lorentz indices
    base=tuple(x for i,h in enumerate((0,1,2,3)+rel) for x in (i,8+h))
    words=Counter({(0,base):1})
    for _ in range(4):
        out=Counter()
        for (power,w),c in words.items():
            # Contract the shortest repeated-index arc using the Clifford algebra.
            idx=[k for k,a in enumerate(w) if a>=8]
            n=len(w)
            arcs=[((j-i)%n,i) for i in idx for j in idx if i!=j and w[i]==w[j]]
            end,start=min(arcs)
            t=w[start:]+w[:start]
            inside=t[1:end];tail=t[end+1:]
            k=len(inside)
            out[power+1,inside+tail]+=c*(-1)**k
            for h,v in enumerate(inside):
                out[power,(v,)+inside[:h]+inside[h+1:]+tail]+=2*(-1)**(k-h-1)*c
        words={k:c for k,c in out.items() if c}
    final=Counter()
    for (power,w),coef in words.items():
        assert sorted(w)==list(range(8))
        for sign,t in pair(w):
            final[power,tuple(sorted(tuple(sorted(p)) for p in t))]+=coef*sign
    return [[p,t,c] for (p,t),c in sorted(final.items()) if c]
@lru_cache(None)
def load():
    data=json.loads(FILE.read_text())
    return data['diagrams'],data['kernels']
def generate():
    diagrams=[];kernels={}
    for i,j in combinations_with_replacement(range(24),2):
        p,a=chain(ORDERS[i]);q,b=chain(ORDERS[j]);r=relative(i,j)
        name=''.join(map(str,r))
        if name not in kernels:kernels[name]=kernel(r)
        diagrams.append([i,j,a*b,1 if i==j else 2,name,[1,*p,2,*q[::-1]]])
    obj=dict(definition='1/4 * sum_{i<=j} sign*mult*kernel_D(v)/(v1^2 v2^2 v3^2 v5^2 v6^2 v7^2). Each kernel row [D power, four pairs of zero-based v indices, coefficient] uses doubled scalar products. Momenta are positive bit masks. Negative propagator signs in sign. No color/coupling/symmetry/Born factor.',
             labels=['q','qbar','g3','g4','g5'],orders=ORDERS,order_photon=0,dots=PAIRS,
             columns=['i','j','sign','mult','relative_kernel','v'],diagrams=diagrams,kernels=kernels)
    FILE.write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print('diagrams',len(diagrams),'kernels',len(kernels),'terms',sum(map(len,kernels.values())),flush=True)

@lru_cache(None)
def by_dimension(D):
    diagrams,kernels=load()
    out={}
    for name,terms in kernels.items():
        row=Counter()
        for p,w,c in terms:row[tuple(map(tuple,w))]+=c*D**p
        out[name]=[(c,w) for w,c in row.items() if c]
    return out
def compute(s,D=4,pairs=False):
    """s: all s_ij in lexicographic order. Floating, symbolic or arbitrary precision types."""
    d={}
    def ip(i,j):
        if (i,j) not in d:d[i,j]=sum(c*t for c,t in zip(dots(i,j),s) if c)
        return d[i,j]
    k=by_dimension(D)
    vals={}
    for i,j,sign,mult,name,v in load()[0]:
        den=prod(ip(h,h)/2 for h in v[1:4]+v[5:])
        num=sum(c*prod(ip(v[a],v[b]) for a,b in w) for c,w in k[name])
        vals[i,j]=sign*num/(4*den)
    return vals if pairs else sum(val*(1 if i==j else 2) for (i,j),val in vals.items())
if __name__=='__main__':generate()
