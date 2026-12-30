"""Direct Clifford algebra proof of the ordered kernel and EERAD3 discrepancy."""
from functools import lru_cache
import sympy as s
a,b,c,d,h,f=s.symbols("a b c d h f")
U=b+c+f
V=d+h+f
B=b+c
G=d+h
A=B*(U*f-2*V)
D=G*(V*f-2*U)
K=2*B*G+(B+G)*f
C=-B*U*f-4*B*G-2*B*f-G*V*f-2*G*f
def numerator():
    X,Y=b/B,h/G
    R=1-a*f/(B*G)
    return s.cancel(B*G*((X-R)*(A*X+K)+Y*(C*X+K-D*R)+D*Y*Y))
# Ordered parton basis p,q,k,l, extra vectors P=p+k,T=p+k+l,M=-q-l,N=-q-k-l,R=k-l.
gram=s.Matrix([[0,a,b,c],[a,0,d,h],[b,d,0,f],[c,h,f,0]])/2
vectors=('p','q','k','l','P','T','M','N','R')
rotation=s.eye(4).col_join(s.Matrix([[1,0,1,0],[1,0,1,1],[0,-1,0,-1],[0,-1,-1,-1],[0,0,1,-1]]))
scalar=rotation*gram*rotation.T
dot={(i,j):scalar[m,n] for m,i in enumerate(vectors) for n,j in enumerate(vectors)}
@lru_cache(None)
def contract(word):
    if not word:return {'':4}
    # gamma^mu a W gamma_mu = 2 W a - a gamma^mu W gamma_mu
    terms={word[1:]+word[0]:2}
    for tail,w in contract(word[1:]).items():terms[word[0]+tail]=terms.get(word[0]+tail,0)-w
    return terms

@lru_cache(None)
def trace(word):
    if not word:return s.Integer(4)
    for idx in ('m','i'):
        if idx not in word:continue
        left,mid,right=word.split(idx)
        return sum(c*trace(left+tail+right) for tail,c in contract(mid).items() if c)
    return sum((-1)**(j-1)*dot[word[0],word[j]]*trace(word[1:j]+word[j+1:])
               for j in range(1,len(word)) if dot[word[0],word[j]]!=0)

def direct():
    tree=(('iPjTm',b*U),('iPmMj',b*h),('mNiMj',V*h))
    current=(('RTm',U),('mNR',V))
    acc=0
    mult=U**2*V**2*b*h*f**2
    # Two gluon sums positive, photon sum -g. The 4D contraction V E = r.
    for J,den in current:
        for T,tden in tree:
            w='p'+T+'q'+J[::-1]
            acc-=s.cancel(mult/(den*tden*f))*(trace(w.replace('j','i'))-2*trace(w.replace('i','l').replace('j','k'))/f)
        for T,tden in current:
            acc+=s.cancel(mult/(den*tden*f**2))*trace('p'+T+'q'+J[::-1])
    return acc,mult

if __name__=='__main__':
    from ca3_spin import reference
    legs=(a,b,c,d,h,f)
    H=numerator()/(6*b*h*U*V*f*f)
    acc,mult=direct()
    def check(expr):
        num=s.fraction(s.cancel(expr))[0]
        assert s.expand(num.subs(a,1-b-c-d-h-f))==0
    check(acc-48*mult*H)
    print('PASS independent gamma trace gives 48 H')
    raw=reference()(*legs)
    fix=reference(False,True)(*legs)
    check(fix-H)
    assert s.cancel(raw-fix-(7**a-7*a)*c*d*d*f/(6*b*h*U**2*V**2))==0
    print('PASS exact LNF/16 comparison and discrepancy')
