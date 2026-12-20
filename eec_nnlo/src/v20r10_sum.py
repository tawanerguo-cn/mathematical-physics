"""Euler IBP for the two remaining hard-branch energies. Multipliers are b times dlog."""
from v20r10_plane import *
from v20rvjet_apush import BoxEuler,mat,delta,Mat,ss
from v20rvjet_astage import grouped
from v20rvjet_afinal import inv,Gt,split,assemble
from v20rvjet_rat import reg
import sympy as s
import contextlib,io
def system(mass,plain,cross=False):
    # indices x,y,r,A=x+y,C=x+r,G=y+r. X=(1-u),y=uv,r=u(1-v).
    if plain:S=[s.Matrix([[q]])for q in (2,2,2,0,0,0)]
    else:
        S=[s.Matrix([[a,0],[k,d]])for a,d,k in zip((3,3,1,-2,0,0),(2,2,0,0,2,0),(-1,1,1,0,0,0))]
    n=S[0].rows
    if mass!=7:S[mask.index(mass)]+=s.eye(n)
    X,Y,Z,A,C,H=S
    if cross:X,Z,A,H=Z,X,H,A
    V=[Y,Z,C,A]
    seed=Y+Z+H+A+C
    F=[s.diag(*([T]*4))for T in (seed,X,s.zeros(n))]
    for i in range(4):
        for j in range(4):
            if i==j:continue
            for l,w in enumerate(delta(1,i,j)[1]):
                if not w:continue
                F[l][i*n:(i+1)*n,i*n:(i+1)*n]+=V[j]*w
                F[l][i*n:(i+1)*n,j*n:(j+1)*n]-=V[j]*w
    return V,F
class Euler(BoxEuler):
    def __init__(self,mass,plain,cross=False):
        self.cross=cross
        self.V,self.T=system(mass,plain,cross)
        self.M=[(),tuple(map(mat,self.V)),tuple(map(mat,self.T))]
def seed(E,mass,plain):
    V=E.V
    a,d=map(int,(V[0][0,0],V[1][0,0]))
    n=V[0].rows
    if E.cross:
        from v20rvjet_period import moments
        S=moments(V[0],V[1],[s.ones(n,1)]+[s.zeros(n,1)]*6)
        return [v.col_join(s.zeros(2*n,1))for v in S[:L]]
    W=reg(gamma(((1,a),(1,d)),((1,a+d),))[1])
    c=s.Matrix([s.Rational(1,a)]*n+[s.Rational(-1,d)]*n+[0]*(2*n))
    assert E.T[0]*c==(a+d+int(mass==6))*c
    return [c*z for z in W[:L]]
def periods(E,mass,plain):
    D=E.M[2];d=D[0].nrows()
    A,P=inv(D[0]);B,H=inv(D[1])
    S=seed(E,mass,plain)
    out=[]
    for l in range(L):
        Y=split(S[l])
        assert all(not P*v for v in Y.values())
        Z=[defaultdict(lambda:Mat(d,1)) for _ in range(3)]
        for j in range(l):
            for const,x in split(S[l-1-j]).items():
                work={():x}
                for _ in range(j):
                    work={(i,)+w:z for w,y in work.items()for i,T in enumerate(D)if(z:=T*y)}
                for w,y in work.items():
                    for i in range(3):
                        for term in s.Add.make_args(s.expand(const*Gt((i,)+w))):
                            if term:
                                r,h=term.as_coeff_Mul()
                                Z[i][h]+=Q(str(r))*y
        Y1=defaultdict(lambda:Mat(d,1));Y1.update(Y)
        for i in range(3):
            for const,v in Z[i].items():Y1[const]+=D[i]*v
        assert all(not H*v for v in Y1.values()),(mass,plain,l)
        for const,v in Y.items():Z[0][const]+=A*v
        for const,v in Y1.items():Z[1][const]-=B*v
        for const in set().union(*Z):
            assert not sum((d0*z[const]for d0,z in zip(D,Z)),Mat(d,1))
        out.append(s.Matrix.vstack(*(assemble(z,d)for z in Z)))
    return out
def pref(plain):
    # gamma(1-b) from plane, plus gamma(1+b)^2/gamma(1+2b) for transverse bubble.
    # gamma(1-b) gamma(1+b)^2/gamma(1+2b) from the two loop simplexes.
    g=gamma(((1,-1),(1,1),(1,1)),((1,2),))[1]
    G=combine(norm()[1],g,gamma(((1,1),(1,-1)))[1])
    if plain:G=combine(G,gamma(((1,1),(1,1)),((1,2),))[1])
    QV=reg(G)
    return [sum(QV[j]*(-1)**(i-j)for j in range(i+1))/2 for i in range(L)]
def totals(W,verbose=False,save=True,cross=False):
    assert not (cross and save)
    groups=defaultdict(dict)
    for (c,n,m,l,(x,y,r,a,C,g)),v in W.items():
        if cross:x,r,a,g=r,x,g,a
        key=(y+r+g+1,x,y,r,C,a),l%2,(c,n)
        groups[m,l==2][key]=v
    total=defaultdict(lambda:s.S.Zero)
    timer=time.perf_counter()
    for (mass,plain),T in sorted(groups.items()):
        target=results/'v20r10_ibp'/f'{mass}_{int(plain)}.json'
        if save and target.exists():
            for c,n,j,q in read(target)['terms']:total[c,n,j]+=s.sympify(q)
            continue
        E=Euler(mass,plain,cross)
        Z=grouped(1,E,T,verbose=verbose)
        D=grouped(2,E,Z,verbose=verbose)
        O=periods(E,mass,plain)
        A=pref(plain)
        S=defaultdict(lambda:s.S.Zero)
        for (p,i,(c,n)),v in D.items():
            assert not p
            for j,q0 in enumerate(v.coeffs()):
                if q0:
                    for h in range(L-j):
                        S[c,n,j+h-5]+=s.Rational(str(q0))*sum(O[k][i]*A[h-k]for k in range(h+1))
        S={k:s.expand(v)for k,v in S.items()if v}
        for k,v in S.items():total[k]+=v
        if save:
            write(target,dict(terms=[[*key,str(v)]for key,v in sorted(S.items())if v],
                              moments=[[*G,i,[str(x)for x in v.coeffs()]]for (p,i,G),v in D.items()]))
        print(mass,int(plain),len(T),len(D),len(S),round(time.perf_counter()-timer,2),flush=True)
        E.coeff.cache_clear()
    return {key:y for key,v in total.items()if(y:=s.expand(v))}
if __name__=='__main__':
    W=collect()
    print('plane keys',len(W),flush=True)
    D=totals(W,True)
    terms=[[colors[c],n,0,j,str(v)]for (c,n,j),v in sorted(D.items())if v]
    write(results/'v20r10_sum.json',dict(scope='Bare RV, z^(n+2b) dz, (k,ell)=(1,0), all 425 rays. Delta regular.',terms=terms,
            keys=['color','n','delta','b','coefficient'],lanes=channels()))
    print(terms)


