"""Rational identities and support closure for the four-body weight reduction."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from collections import Counter
from itertools import combinations,product
from functools import lru_cache
import json
import sympy as S
from v20rfglobal_tree import relevant,results
from v20wglobal import archive
from v20jetr import make,ring,ang

def powerset(q):
    for i in range(len(q)+1):yield from combinations(q,i)

def swap(key,j,k):
    I,p,J=key
    t=lambda a: k if a==j else j if a==k else a
    def mask(m):
        return sum(1<<t(h)for h in range(4)if m>>h&1)
    return (tuple(sorted(map(mask,I))),
            tuple(sorted(ang.index(tuple(sorted(map(t,ang[h]))))for h in p)),
            tuple(sorted(map(mask,J))))

def covers():
    R=relevant()
    def pick(key):
        I,p,J=key
        for i,(L,q,B)in enumerate(R):
            if L==I and q==p and set(J)<=set(B):return i
        raise ValueError(key)
    out={}
    for i,(I,p,J)in enumerate(R):
        if len(p)+len(I)!=4:continue
        assert I==(7,)and {0,2}<=set(p)or I==(13,)and {0,1}<=set(p)
        taken=[]
        for A in powerset(I):
            for q in powerset(p):
                key=A,q,J
                if not A and i==80:key=swap(key,2,3)
                if not A and i==138:key=swap(key,0,1)
                taken.append(pick(key))
        out[i]=taken
    assert sorted(out)==[80,85,86,138,139,140]
    mixed={}
    for p in [(0,2),(0,1),(1,2),(0,4),(2,4)]:
        seq=[]
        for q,J,A in product(tuple(powerset(p)),[(7,),(13,)],((),(7,),(13,))):
            seq.append(pick((A,q,J)))
        mixed[str(p)]=seq
    return out,mixed

def elementary():
    z,l,h,L,r,m,d,X,Y,b,R,B,u,v=S.symbols('z l h L r m d X Y b R B u v')
    alpha=z*l/(z-l)
    assert S.factor(alpha.diff(l)-z**2/(z-l)**2)==0
    assert S.factor(alpha/(z+alpha)-l/z)==0
    assert S.factor(1/(z+alpha)-(z-l)/z**2)==0
    assert S.factor(alpha*z/(z+alpha)-l)==0
    P=S.Matrix([R/(1+u),B+R*u/(1+u),R*u/(1+u),R*v/(1+v)])
    assert S.factor(P.jacobian([R,B,u,v]).det()*(1+u)**2*(1+v)**2/R**2) in (-1,1)
    k,l0=S.symbols('k l0')
    n=k+2-L
    ez=-(l0+k+1-n+1+b)-(b-k+L)-(k-2*b-2*L-l)
    assert S.expand(ez-(l-l0))==0
    x,y,a,c,t,s=S.symbols('x y a c t s')
    U=1+a*(1+t);P=1+x;Z=t+c*(1+t);K=Z+(1+c)*y*t
    x0=x/U;R=P*(1+c)*y;r=R*t/Z
    S0=x-x0+s*P;p=x-x0;g=1+x0+r
    assert S.factor((g+S0)-P*(K+s*Z)/Z)==0
    assert S.factor((g+p)-P*K/Z)==0
    T=R/r-1
    A=R/r*(g+S0)/(g+p)*U/Z
    H=p*(g+S0)*R/(x0*P*s*r)
    assert S.factor(T-c*(1+t)/t)==0
    assert S.factor(A-U*(K+s*Z)/(t*K))==0
    assert S.factor(H-a*(1+t)*(K+s*Z)/(s*t))==0
    # On two spectator coordinates the radial change leaves a determinant minor.
    X,Y,Z,A,B,C=S.symbols('X Y Z A B C')
    D=S.Matrix([[X,C,B],[C,Y,A],[B,A,Z]]).det()
    assert S.expand(D-(X*Y*Z-X*A*A-Y*B*B-Z*C*C+2*A*B*C))==0
    assert D.diff(Z)==X*Y-C*C
    assert (D.diff(Z)).diff(Y)==X
    return True

basis=[S.zeros(3,1)]+[S.eye(3)[:,i]for i in range(3)]
def edge(i,j):
    return basis[j]-basis[i]
def outer(v):return v*v.T
x,y,r,s=S.symbols('x y r s')
E=x,y,r,s
def mass(m):
    return sum((E[i]*E[j]*outer(edge(i,j)) for i,j in combinations(range(4),2)
                if m>>i&1 and m>>j&1),S.zeros(3))

def geometry():
    # The coordinate on edge 01 may be varied without moving the Schwinger axes.
    w=S.symbols('w')
    zero=S.zeros(3)
    for j in (0,2):
        a=edge(*ang[j]); d=edge(0,1)
        f,g=(x*r,y*r)if j==0 else(y*r,x*r)
        sg=-1 if j==0 else 1
        u=(x*y+g)*d+sg*g*a
        gamma=f+g-g*g/(x*y+g)
        assert (mass(7)-gamma*outer(a)-outer(u)/(x*y+g)).applyfunc(S.factor)==zero
        for h in (1,4):
            B=S.Matrix.hstack(a,edge(*ang[h]),u)
            assert S.factor(B.det())!=0
    for p in [(0,1,2),(0,1,3)]:
        assert abs(S.Matrix.hstack(*(edge(*ang[j])for j in p)).det())==1

@lru_cache(None)
def matrix_rank(I,p,radial):
    # For U only the two spectator directions matter.
    fixed=set(radial)
    spec=[i-1 for i in range(1,4)if i not in fixed]
    def col(M):
        A=M.extract(spec,spec)
        return S.Matrix([A[0,0],A[1,1],A[0,1]])
    B=[col(mass(m))for m in I]+[col(outer(edge(*e)))for e in p]
    return S.Matrix.hstack(*B).rank()

def six():
    R=relevant()
    out={}
    for tag,key,P in archive():
        if len(P['axes'])!=6:continue
        radial=(0,1)
        if tag.startswith('m'):
            mode,j=key
            p=((1,4)[mode],)if mode<2 else ((0,2)[j-1],)
            edges=tuple(ang[i]for i in p)
            I=(7,13)
        else:
            I,p,J=key
            edges=tuple(ang[i]for i in p)
            if tag in ('g148_0','g166_0'):
                radial=edges[0]
                edges=((0,1),(2,3))
        assert len(I)+len(edges)==3
        rank=matrix_rank(I,edges,radial)
        if radial!=(0,1):assert rank==2
        out[tag]=rank
    return out

def classify(tag,key):
    if tag.startswith('m'):
        mode,j=key
        if mode!=2:p=((1,4)[mode],)
        elif j:p=((0,2)[j-1],)
        else:p=()
        return (7,13),p
    return key[:2]

@lru_cache(None)
def determinant_case(I,p):
    C=[outer(edge(*ang[j]))for j in p]+[mass(m)for m in I]
    n=len(C)
    assert n in (2,3)
    if n==2:
        C=[M.extract([1,2],[1,2])for M in C]
        if S.Matrix.hstack(*(S.Matrix([M[0,0],M[1,1],M[0,1]])for M in C)).rank()<2:
            return 'U_translation'
        # The first matrix has rank 1.  For I=(7,13) it is the 7 matrix.
        assert C[0].rank()==1
        assert S.expand((C[0]+C[1]).det()-C[1].det())!=0
        return 'U_linear'
    assert p
    i=ang[p[0]]
    assert C[0].rank()==1
    if len(p)==1:
        assert I==(7,13)
        if not all(I[0]>>h&1 for h in i):C[1],C[2]=C[2],C[1]
    a,b,c=C
    if (a+b+c).rank()==2:
        assert len(p)==2 and len(I)==1
        assert S.Matrix.hstack(*(M.reshape(9,1)for M in C)).rank()==3
        return 'F_quadratic'
    # Contracting edge i leaves b with rank one in the quotient.
    assert (a+b).rank()==2
    assert S.expand((a+b+c).det()-(a+b).det()-(a+c).det()-(b+c).det()
                    +a.det()+b.det()+c.det())!=0
    return 'F_linear'

def second_bound():
    out={}
    for tag,key,P in archive():
        if len(P['axes'])not in (5,6):continue
        I,p=classify(tag,key)
        out[tag]='central_kernel'if tag in ('g148_0','g166_0')else determinant_case(I,p)
    return out

def monomial():
    # The resonant Euler case with equal diagonal powers is integrated in Z.
    X,Y,Z=S.symbols('X Y Z')
    Q=X*Y-Z*Z
    count=0
    for a,n in product(range(5),repeat=2):
        k=a+n+2
        P=-((X*Y)**a)/2*sum(S.binomial(n,j)*(X*Y)**(n-j)*(-1)**j*
              Q**(j-k+1)/(j-k+1)for j in range(n+1))
        assert S.cancel(P.diff(Z)-(X*Y)**a*Z**(2*n+1)/Q**k)==0
        count+=1
    return count

def run():
    A,B=covers()
    elementary()
    geometry()
    C=six()
    E=second_bound()
    D=monomial()
    obj=dict(seven_single=A,seven_cross=B,six_rank=C,
             counts=Counter(C.values()),resonant_samples=D,
             second_bound=E,second_counts=Counter(E.values()),
             seven_rank_one_bases=6,checked_gaussian_and_harmonic_identities=True)
    (results/'v20wglobal_weight.json').write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
    print('seven',len(A),len(B),'six',Counter(C.values()),'resonant',D,'next',Counter(E.values()))
if __name__=='__main__':run()
