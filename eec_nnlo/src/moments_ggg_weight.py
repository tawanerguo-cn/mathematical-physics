"""Singlet ggg integral of z(1-z), exact via GPL at one and numerical via split path."""
import json
import sympy as s
from functools import lru_cache
from moments_ggg import calc,ROOT,x,y,w,v,split,shuffle,at_one
from mpmath import mp

@lru_cache(None)
def C(word,n,j=0):
    if n<0 or j>len(word):return s.Integer(0)
    if n==0:
        if j==len(word) and all(not b for b in word):return 1/s.factorial(j)
        return s.Integer(0)
    if not word:return s.Integer(0)
    b=word[0]
    if b==0:rhs=C(word[1:],n,j)
    else:rhs=-sum(s.Integer(b)**(k-n)*C(word[1:],k,j) for k in range(n))
    return (rhs-(j+1)*C(word,n,j+1))/n

@lru_cache(None)
def G(word):
    if not word:return s.Integer(1)
    if word[0]==1:mix=shuffle((1,),word[1:])
    elif word[-1]==0:mix=shuffle((0,),word[:-1])
    elif all(k in (0,1) for k in word) and len(word)<=5:return at_one(word)
    else:return s.Symbol('G'+''.join('M' if k==-1 else str(k) for k in word))
    return -sum(c*G(u) for u,c in mix.items() if u!=word)/s.Integer(mix[word])

@lru_cache(None)
def decomp(b,n,t):
    return list(split((v-b)**(1-n)/(v-t),v,(0,1,2,-1)))

@lru_cache(None)
def integrate(b,n,word):
    if n==1:return G((b,)+word)
    if b==1:
        upper=s.Integer(-1)**(n-1)*sum(C(tuple(1-u for u in word[:j]),n-1)*G(word[j:]) for j in range(len(word)+1))
    else:upper=s.Integer(1-b)**(1-n)*G(word)
    if b==0:lower=C(word,n-1)
    else:lower=s.Integer(-b)**(1-n)*int(not word)
    if word:
        extra=sum(c*integrate(h,m,word[1:]) for h,m,c in decomp(b,n,word[0]))
    else:extra=s.Integer(0)
    return (upper-lower-extra)/s.Integer(1-n)

def outer(B):
    return s.expand(sum(g*integrate(b,n,word) for word,f in B.items() for b,n,g in split(f,v,(0,1,2,-1))))

def numerical(result,dps=62):
    # Split path at 1/2. Every letter in each half has modulus >= 1, apart from zero.
    with mp.workdps(dps+12):
        N=4*dps+40
        log=-mp.log(2)
        @lru_cache(None)
        def series(word):
            if not word:return [[mp.mpf(n==0)] for n in range(N)]
            b=word[0]
            tail=series(word[1:])
            m=len(tail[0])+(1 if all(not h for h in word) else 0)
            S=[mp.mpf(0)]*m
            a=[S[:]]
            if all(not h for h in word):a[0][-1]=1/mp.factorial(len(word))
            for n in range(1,N):
                if b:
                    for j,u in enumerate(tail[n-1]):S[j]=(S[j]-u)/b
                else:S[:len(tail[n])]=tail[n]
                c=S[:]
                for j in reversed(range(m)):
                    c[j]=(c[j]-((j+1)*c[j+1] if j+1<m else 0))/n
                a.append(c)
            return a
        @lru_cache(None)
        def half(word):
            z=mp.mpf(0)
            for row in reversed(series(word)):
                t=mp.mpf(0)
                for r in reversed(row):t=t*log+r
                z=z/2+t
            return z
        values={}
        for t in result.free_symbols:
            word=tuple(-1 if q=='M' else int(q) for q in t.name[1:])
            values[t]=s.Float(mp.nstr(mp.fsum((-1)**i*half(tuple(1-u for u in word[i-1::-1]) if i else ())*half(word[i:]) for i in range(len(word)+1)),dps),dps)
        return result.subs(values).evalf(dps-8)

def run():
    weight=x*y*w/(v*(1-y)*(x+y))
    B=calc(weight)
    (ROOT/'data/moments_ggg_z1mz.json').write_text(json.dumps([[list(k),str(f)] for k,f in B.items()],indent=1))
    print('basis',len(B),flush=True)
    z=outer(B)
    print('exact',z,flush=True)
    num=numerical(z)
    print('numeric',num,flush=True)
    ref=json.loads((ROOT/'results/amplitude_dalitz.json').read_text())['50']['z(1-z)']
    err=(num-s.Rational(ref)).evalf(14)
    assert abs(err)<s.Rational(1,10**17),err
    (ROOT/'results/moments_ggg_z1mz.json').write_text(json.dumps(dict(exact=str(z),decimal=str(num),exact_minus_dalitz50=str(err)),indent=2))

if __name__=='__main__':run()
