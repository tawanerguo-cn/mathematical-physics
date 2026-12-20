"""Leave the gg Schwinger parameter unevaluated. Three separated U scales."""
from v20mixtri import *
from v20rvjet_period import sym
from v20rvjet_fastpush import FastEuler
def terms2():
    N,D=kernel()
    for ex,w in N.terms():
        j,k,l,d,e=map(int,ex[2:7])
        L=[(y,e-1),(z,-1),(y+z,-2),(S,2-d-e),
           (U,l-2),(1-U,1-l),(V,k-1),(y-V,-k),(U+V,j-1),(z+U+V,-j)]
        q=R(-w)*poch(j,1)/8/poch(2-l,-2)/poch(1-k,-1)/poch(2,4)
        yield tuple((p,n)for p,n in L if n),0,q
def chain2(delta):
    A=[(y,1),(z,1),(S,-delta),(U,2),(1-U,-2),(V,1),(y-V,-1),(U+V,1),(z+U+V,-1)]
    G=[]
    for name in ['h','Y','X']:
        e=Push([(p,s.Matrix([[n]]))for p,n in A]if not G else G[-1].next,name,extra=[(y+z,None),(S,None)]if name=='X'else None)
        G.append(e)
    return G
def tangents2(G):
    E,F=G[:2]
    terms=[]
    Z=s.S.Zero;q=s.Rational
    for g1,j,W in [((2,-2),1,(q(1,2),)*4), ((3,-2),1,(q(-1,6),Z,q(-1,6),q(-1,2))),
        ((2,-3),4,(q(1,6),Z,q(-1,3),Z))]:
        def win(r):return W[0] if r==U else W[1] if r in (1-U,U-1) else W[2] if r==U+V else W[3]
        assert not any(sum((win(r)*sym(m) for r,m in zip(E.poles,E.M)),s.zeros(1)))
        A=s.Matrix([q for r,m in zip(E.poles,E.B)if m is not None for q in win(r)*sym(m)])
        B0=s.zeros(F.n,1);out=[]
        for r,m,C in zip(F.poles,F.M,F.B):
            a0=s.Rational(1,j)if r==V else s.S.One if r in (y-V,V-y) else s.S.Zero
            B0+=a0*sym(m)*A
            if C is not None:out.extend(a0*sym(C)*A)
        assert not any(B0),(j,B0)
        arg=list(g1)+[j,-1]
        den=[sum(g1),j-1]
        g=gamma([(1,z0)for z0 in arg],[(1,z0)for z0 in den])[1]
        terms.append([x*s.Matrix(out)for x in reg(g)[:6]])
    return [a+b+c for a,b,c in zip(*terms)]
def solve(delta):
    G=chain2(delta)
    Y0=axis(G[2],tangents2(G),'aX')
    T=pack(terms2(),0)
    print('input',shape(T))
    for e in G:
        with contextlib.redirect_stdout(None):
            T=FastEuler(e).run(T)
        print(e.name,shape(T),flush=True)
    A=Integrals(G,Y0)
    R0=A.contract({k:Series([0]+v.coeffs()[:7],prec=NQ)for k,v in T.items()})
    print(R0,flush=True)
    g=reg(gamma([(1,1)],[(1,-2),(1,-1),(1,4)])[1])
    return [s.expand(2**(-k)*sum(R0[k-j]*g[j]for j in range(k+5)))for k in range(-4,1)]
if __name__=='__main__':
    K=json.loads((root/'results/v20mixtri.json').read_text(encoding='utf8'))
    d=s.Symbol('d');eq=[s.sympify(g,locals={'d':d})for g in K['polynomial_in_delta']]
    T={}
    for n in (10,11,12,13,14):
        with contextlib.redirect_stdout(None):v=solve(n)
        assert all(s.expand(x.subs(d,n)-y)==0 for x,y in zip(eq,v))
        T[n]=v
        print('alternate determinant order',n,'OK',flush=True)
    P0,V0=reconstruct(T)
    assert [str(x)for x in V0]==K['values']
    W0={'auxiliary_tilts':list(T),'values':list(map(str,V0)),'number_of_equalities':25}
    (root/'results/v20mixtri_other.json').write_text(json.dumps(W0,indent=2)+'\n',encoding='utf8')
