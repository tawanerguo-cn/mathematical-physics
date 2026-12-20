"""Independent external spin contractions for the integrated s34 branch."""
from functools import lru_cache
import sympy as S

def ordered(kin,D,extra=False):
    """Trace against J.r E/f in the 34 color ordering, at symbolic D."""
    a,b,c,d,h,f=map(S.sympify,kin)
    U,V=b+c+f,d+h+f
    rotation=S.eye(4).col_join(S.Matrix([[1,0,1,0],[1,0,1,1],[0,-1,0,-1],[0,-1,-1,-1],[0,0,1,-1],[1,0,0,1],[0,-1,-1,0]]))
    gram=S.Matrix([[0,a,b,c],[a,0,d,h],[b,d,0,f],[c,h,f,0]])/2
    mat=rotation*gram*rotation.T
    labels='pqklPTMNRZW'
    dot={(i,j):mat[r,s] for r,i in enumerate(labels) for s,j in enumerate(labels)}
    @lru_cache(None)
    def contract(word):
        if not word:return {'':D}
        terms={word[1:]+word[0]:2}
        for t,z in contract(word[1:]).items():
            terms[word[0]+t]=terms.get(word[0]+t,0)-z
        return terms
    @lru_cache(None)
    def trace(word):
        if not word:return S.Integer(4)
        for idx in ('m','i'):
            if idx not in word:continue
            left,mid,right=word.split(idx)
            return sum(z*trace(left+t+right) for t,z in contract(mid).items() if z)
        return sum((-1)**(j-1)*dot[word[0],word[j]]*trace(word[1:j]+word[j+1:])
                   for j in range(1,len(word)) if dot[word[0],word[j]])
    tree=(('iPjTm',b*U),('iPmMj',b*h),('mNiMj',V*h))
    current=(('RTm',U),('mNR',V))
    acc=0
    for J,den in current:
        for T,tden in tree:
            w='p'+T+'q'+J[::-1]
            acc-=(trace(w.replace('j','i'))-2*trace(w.replace('i','l').replace('j','k'))/f)/(den*tden*f)
        for T,tden in current:
            acc+=(D-3)*trace('p'+T+'q'+J[::-1])/(den*tden*f**2)
    if not extra:return acc
    # Y insertion gives -2 (J.g3) k.g4 / f before the commutator sign.
    # In the difference of the two Born orderings, g4 -> k leaves +J^i
    # from the two 3g terms, after the g3 physical projector.
    direct=[(T.replace('j','k'),m) for T,m in tree]
    reverse=[('kZiTm',-c*U),('kZmWi',-c*d),('mNkWi',-V*d)]
    Jindex=[(J.replace('R','i'),m) for J,m in current]
    accY=0
    for J,m in Jindex:
        for T,n in direct+reverse+Jindex:
            w='p'+T+'q'+J[::-1]
            proj=trace(w)
            for u,v in [('k','l'),('l','k')]:
                proj-=2*trace(w.replace('i',u,1).replace('i',v))/f
            accY-=2*proj/(m*n*f)
    return acc,accY

def spin(kin,D):
    """Born-interfered (T_W,T_Y), including all normalization in the table."""
    a,b,c,d,h,f=kin
    L,Y=ordered(kin,D,True)
    return -(L+ordered((a,c,b,h,d,f),D))/64,Y/64

def factors(kin,D):
    """Integrated rational (FAA,FAf) coefficients to multiply the scalar bubble."""
    D=S.sympify(D)
    W,Y=spin(kin,D)
    return ((D**2+D-11)*W/(2*(D-4)*(D-1))+(3*D-8)*Y/(4*(D-4)),
            2*(D-4)*W/((D-2)*(D-1)))

