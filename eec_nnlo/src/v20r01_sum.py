"""Exact open-angle Laurent coefficients of the complete RV (0,1) lane."""
import json
import sympy as s
from v20r01_de import F,PDE
from v20r01_reduce import coeff
from v20rvjet_rat import b,norm,gamma,reg,combine
from v20jetone_exact import periods
from v20input import results,colors

def expand(U):return U.applyfunc(s.expand)
def primitive(Y,matrices,N,G,slope):
    """b times logarithmic primitives on [0,1].  The chosen solution starts
    as x^(slope*b)Y, with Y independent of x.  Pole +1 is eliminated by IBP."""
    dimension=Y[0].rows
    mats={k:s.SparseMatrix(v)for k,v in matrices.items()}
    assert all(mats[0]*v==slope*v for v in Y)
    out={k:[s.zeros(dimension,1)for j in range(N+1)]for k in matrices}
    for j,y in enumerate(Y):
        out[0][j]+=y/slope
        table={():y}
        for h in range(1,N-j+1):
            for w,v in table.items():
                for i in mats:
                    if i==1:continue
                    q=G((i,)+w)
                    if q:out[i][h+j]+=v*q
            if h<N-j:table={(i,)+w:A*v for i,A in mats.items()for w,v in table.items()}
    K=-mats[1].inv()
    for j in range(N+1):
        out[1][j]=K*sum((a*out[i][j] for i,a in mats.items()if i!=1),s.zeros(dimension,1))
        for i in mats:out[i][j]=expand(out[i][j])
    return out

def masters(N):
    G=periods(N)
    h=s.Rational(1,2)
    E=primitive([s.Matrix([1,h,0,1,h])],{0:F[0],1:F[1]},N,G,3)
    # J_U=b*(f/(1-f))^b B_{1-f}(b,1-b), including the second branch f^b.
    extra=reg(gamma(((1,-1),(1,1)))[1])
    T=primitive([s.Matrix([0,0,a,0,0])for a in extra[:N+1]],{0:F[0],1:F[1]},N,G,4)
    V=[]
    for j in range(N+1):
        y=(E[0][j]+T[0][j]).col_join(E[1][j]+T[1][j]).col_join(s.zeros(10,1))
        V.append(y)
    # P=2u/(1+u), and P^(6b) at the origin supplies 2^(6b).
    mat={0:PDE[0],1:PDE[1],-1:-sum(PDE,s.zeros(20))}
    U=primitive(V,mat,N,G,6)
    return [[expand((U[j][k]if j<2 else s.zeros(20,1))-U[-1][k])for k in range(N+1)]for j in range(3)]
def pref(N):
    # norm times Gamma(1-b), Gamma(1+b)^2/Gamma(1+2b) from t,
    # B(b,b), and (2^(6b)/b^2) from the two endpoint primitives.
    r,t=norm()
    q,w=gamma(((1,-1),(1,1),(1,1),(0,1),(0,1)),((1,2),(0,2)))
    c=reg(combine(t,w))
    return r*q/b**2,[s.expand(sum(c[i]*(6*s.log(2))**(j-i)/s.factorial(j-i)for i in range(j+1)))for j in range(N+1)]
def answer(data,top=0):
    assert top<=0
    N=3-min(v.val()for k,v in data)+top
    assert N<=6
    U=masters(N)
    factor,L=pref(N)
    totals={}
    for (c,k,j,i),v in data:
        t=totals.setdefault((colors[c],k),[s.S.Zero]*(N+1))
        scaled=v*factor
        if scaled.val()>top:continue
        for n,q in scaled.series(top).items():
            assert n>=top-N
            for m in range(1+top-n):t[N+n+m-top]+=q*U[j][m][i]
    out=[]
    for (c,k),V in sorted(totals.items()):
        V=list(map(s.expand,V))
        for i in range(N+1):
            v=s.expand(sum(V[h]*L[i-h]for h in range(i+1)))
            assert not v.free_symbols and (not v or k>=-1),(c,k,i,v)
            if v:out.append([c,k,0,i-N+top,str(v)])
    return out
def make(n=0):
    V=answer(list(coeff(n)))
    obj=dict(scope='All 240 bare RV (k,ell)=(0,1) rays. dz, Born-normalized, a^3, b=-epsilon. Strip z^(n+2b+delta). No UV, no other rays.',
             keys=['color','n','delta_power','b_power','coefficient'],maximum=n,
             terms=V)
    print(*V,sep='\n')
    path=results/('v20r01_sum.json'if n==0 else f'v20r01_sum_{n}.json')
    path.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    make(int(sys.argv[1])if len(sys.argv)>1 else 0)
