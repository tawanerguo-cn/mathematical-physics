"""External spin polynomials with one common denominator per color ordering."""
from flint import fmpq_mpoly_ctx,fmpq
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]
ctx=fmpq_mpoly_ctx.get(('a','b','c','d','h','f','D'))
a,b,c,d,h,f,D=ctx.gens()
U,V=b+c+f,d+h+f
M=b*h*f*f*U*U*V*V
vec={'p':(1,0,0,0),'q':(0,1,0,0),'k':(0,0,1,0),'l':(0,0,0,1),
    'P':(1,0,1,0),'T':(1,0,1,1),'M':(0,-1,0,-1),'N':(0,-1,-1,-1),
    'R':(0,0,1,-1),'Z':(1,0,0,1),'W':(0,-1,-1,0)}
def scalar(x,y):
    return sum((x[i]*y[j]+x[j]*y[i])*s for (i,j),s in zip(combinations(range(4),2),ctx.gens()))/2
dot={(i,j):scalar(x,y) for i,x in vec.items() for j,y in vec.items()}
@lru_cache(None)
def contract(word):
    if not word:return {'':D}
    terms={word[1:]+word[0]:2}
    for t,z in contract(word[1:]).items():
        terms[word[0]+t]=terms.get(word[0]+t,0)-z
    return terms
@lru_cache(None)
def trace(word):
    if not word:return ctx.constant(4)
    for idx in ('m','i'):
        if idx not in word:continue
        left,mid,right=word.split(idx)
        return sum(z*trace(left+t+right) for t,z in contract(mid).items() if z)
    return sum(((-1)**(j-1)*dot[word[0],word[j]]*trace(word[1:j]+word[j+1:])
               for j in range(1,len(word)) if dot[word[0],word[j]]),ctx.constant(0))
def swapped(H):return H.compose(a,c,b,h,d,f,D)
def build():
    tree=(('iPjTm',b*U),('iPmMj',b*h),('mNiMj',V*h))
    current=(('RTm',U),('mNR',V))
    acc=0
    for J,den in current:
        for T,tden in tree:
            w='p'+T+'q'+J[::-1]
            acc-=(f*trace(w.replace('j','i'))-2*trace(w.replace('i','l').replace('j','k')))*(M/(den*tden*f**2))
        for T,tden in current:
            acc+=(D-3)*trace('p'+T+'q'+J[::-1])*(M/(den*tden*f**2))
    Jindex=[(J.replace('R','i'),m) for J,m in current]
    def Ypart(terms,denom):
        out=0
        for J,m in Jindex:
            for T,n in terms:
                w='p'+T+'q'+J[::-1]
                proj=f*trace(w)
                for u,v in [('k','l'),('l','k')]:
                    proj-=2*trace(w.replace('i',u,1).replace('i',v))
                out-=2*proj*(denom/(m*n*f*f))
        return out/64
    direct=[(T.replace('j','k'),m) for T,m in tree]
    reverse=[('kZiTm',-c*U),('kZmWi',-c*d),('mNkWi',-V*d)]
    return -acc/64,Ypart(direct+Jindex,M),swapped(Ypart(reverse,swapped(M)))

def encode(P):
    return [[int(t.p),int(t.q),*map(int,key)] for key,t in P.terms()]

def save():
    P,Q,R=build()
    data={'args':list(ctx.names()),'denominator':'b*h*f^2*(b+c+f)^2*(d+h+f)^2',
          'swap':'exchange b,c and d,h simultaneously',
          'W':'P/M+swap(P/M)','Y':'Q/M+swap(S/M)',
          'P':encode(P),'Q':encode(Q),'S':encode(R)}
    (ROOT/'results'/'v4g_spin.json').write_text(json.dumps(data,separators=(',',':'))+'\n')

if __name__=='__main__':save()
