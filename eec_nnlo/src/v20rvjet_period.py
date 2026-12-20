"""Canonical logarithmic moments at u=0,1 and t=0,1 through weight six."""
from v20rvjet_rat import *
from v20rvjet_can import angle,xp,kron,block,system
from itertools import product
from v20jetpair_exact import mzv
from moments_euler import shuffle

@lru_cache(None)
def word(w):
    if not w or w[0]==0:return s.expand(mzv()(w))
    if len(w)==1:return s.S.Zero
    D=shuffle((1,),w[1:])
    return s.expand(-sum((v*word(t) for t,v in D.items()if t!=w),s.S.Zero)/D[w])
def sym(M):
    return s.Matrix([[s.Rational(str(x))for x in r]for r in M.tolist()])
@lru_cache(None)
def letters(n):
    D={}
    for w in product((0,1),repeat=n):
        q=word(w)
        D[w]={}
        for v in s.Add.make_args(q):
            a,p=v.as_coeff_Mul()
            if a:D[w][p]=Q(str(a))
    return D
def transform(A,B):
    d=A.rows
    M=mat(A),mat(B)
    previous={():eye(d)}
    phi=[s.eye(d)]
    left=[s.zeros(d)];right=[s.zeros(d)]
    for n in range(1,N+1):
        Q1=defaultdict(lambda:Mat(d,d))
        Q2=defaultdict(lambda:Mat(d,d))
        Q3=defaultdict(lambda:Mat(d,d))
        nxt={}
        for w,x in letters(n).items():
            v=previous[w[1:]]
            nxt[w]=M[w[0]]*v
            for p,q in x.items():
                Q1[p]+=nxt[w]*q
                if w[0]:Q3[p]+=v*q
                else:Q2[p]+=v*q
        for a,j in [(phi,Q1),(left,Q2),(right,Q3)]:
            a.append(sum((p*sym(v)for p,v in j.items()),s.zeros(d)))
        previous=nxt
    return phi,left,right
def inverse(A):
    if A.det(method='domain-ge'):
        return A.inv(),s.zeros(A.rows)
    z=s.Symbol('z')
    ch=A.charpoly(z).as_poly()
    p=ch.as_expr()
    m=min(i for (i,),q in ch.terms()if q)
    g=s.cancel(p/z**m)
    I=s.eye(A.rows)
    if g==1:return s.zeros(A.rows),I
    k=s.invert(z**(m+1),g,z)
    coeff=s.Poly(k*z**m,z).all_coeffs()
    M=s.zeros(A.rows)
    for c in coeff:M=M*A+c*I
    return M,I-M*A
def moments(A,B,initial):
    # b times the integrals of dx/x and dx/(x-1). Residues are b*A, b*B.
    phi,L,R=transform(A,B)
    iA,P=inverse(A);iB,Q0=inverse(B)
    K=[]
    for j in range(N+1):
        x=sum((phi[k]*initial[j-k]for k in range(j+1)),s.zeros(A.rows,1)).applyfunc(s.expand)
        y=sum((L[k]*initial[j-k]for k in range(j+1)),iA*initial[j]).applyfunc(s.expand)
        z=sum((R[k]*initial[j-k]for k in range(j+1)),-iB*x).applyfunc(s.expand)
        assert (P*initial[j]).applyfunc(s.expand).is_zero_matrix,('left pole',j,P*initial[j])
        assert (Q0*x).applyfunc(s.expand).is_zero_matrix,('right pole',j,Q0*x)
        assert (A*y+B*z).applyfunc(s.expand).is_zero_matrix
        K.append(y.col_join(z))
    return K
def spin_initial(slopes):
    # The common 1/(1+(a+p+q+2)b) is carried by the rational prefactor.
    a,p,q=slopes
    l=1+a+p
    g=reg(gamma(((1,l),(1,1+q)),((1,l+q+1),))[1])
    d=reg(gamma(((1,1),(1,a+1),(1,1+p),(1,-l)),((1,-a),(1,-p),(1,l+1)))[1])
    v,w=(1+p,a)if a==3 else(a+1,p)
    return [s.Matrix([x,0,(v*x+w*y)/l])for x,y in zip(g,d)]
def push(U,F):
    U0,U1,U2=U
    d=U0.rows
    # Basis is W0,W1. W2 is recovered by the exact logarithmic relation.
    D=F[0][:d,:d]
    H=F[1][:d,:d]
    A=block(D-U0,-U1,-U0,D-U1)
    B=block(H,0*H,U0,H+U1+U2)
    return A,B
@lru_cache(None)
def period(kind,slopes,exp):
    U,F=system(kind,slopes,exp)
    T=push(U,F)if exp[-1]else F
    if kind in ('eik','six'):
        h=reg(gamma(((1,2),(1,-1)),((1,1),))[1])
        const=[s.Matrix([1,1,2,0,0])*(i==0 and 1 or 0)-s.Matrix([0,0,1,0,0])*h[i] for i in range(N+1)]
        if kind=='six':const=[v.col_join(s.zeros(1,1))for v in const]
    else:
        d=2 if kind=='lambda'else 1
        const=[s.ones(d,1)]+[s.zeros(d,1)]*N
    if slopes is None or len(slopes)==2:
        a=s.eye(angle(slopes)[0].rows)[:,0]
        init=[kron(c,a)for c in const]
    else:
        init=spin_initial(slopes)
    C=moments(U[0],U[1],init)
    if not exp[-1]:
        d=U[0].rows
        C=[v[:d,:].col_join(s.zeros(d,1))for v in C]
    K=moments(*T,C)
    return K
if __name__=='__main__':
    import time
    for k in ('eik','lambda','plain'):
        for j in (0,1):
            slopes=(3,-3)if j else None
            t=time.time()
            M=period(k,slopes,(2,5,1,1+3*j,-8))
            print(k,j,'time',time.time()-t,'example',M[4][0],flush=True)
