"""Exact X=Y=0 residues before angular integration. See derivations/v4b_loop.md."""
import sympy as s
import json
from v4b_branch import terms,ROOT
g,A,B=s.symbols('g A B')
pairs=((0,1,2,3,4,5),(5,1,3,2,4,0),(1,0,2,3,5,4),(4,0,3,2,5,1),(2,0,1,4,5,3),(3,0,4,1,5,2))
def leading():
    reg,spin=terms()
    out={}
    def F(a,b,c):return (a*a+b*b+2*c*(a+b+c))/(a*b)
    expected=[F(A,B,g),0,0,F(A,g,B),F(B,g,A),0]
    for theta,swap in [(0,0),(0,1),(1,0),(1,1)]:
        i=(1-theta)*(1-swap);j=(1-theta)*swap
        # Columns: coefficient, power of l, power of tau. Inner m=l, small angle=l*tau.
        # Outer small angle=l, m=l*tau. Then l^2 tau selects the corner residue.
        legs=[(g,0,0),(A if theta or i else g/B,1,i),(A,0,0),
              (B if theta or j else g/A,1,j),(B,0,0),(s.Integer(1),1,theta)]
        for k,P in enumerate(pairs):
            L=[legs[t] for t in P]
            a,b,c,d,e,f=[x if y==0 else 0 for x,y,z in L]
            U=b+c+f; V=d+e+f
            assert U and V
            def residue(poly,extra):
                t=[theta,theta,i,i,j,j][k]
                res=0
                for h,v in poly.terms():
                    powers=[int(x)-y for x,y in zip(h,[0,1,1,1,1,1+extra])]
                    alpha=2+2*extra+sum(m*y for m,(x,y,z) in zip(powers,L))
                    beta=1+t*extra+sum(m*z for m,(x,y,z) in zip(powers,L))
                    assert alpha>=0 and beta>=0,(theta,swap,k,L,h,v,alpha,beta)
                    if alpha or beta:continue
                    res+=s.Rational(int(v.p),int(v.q))*s.prod(x**m for m,(x,y,z) in zip(powers,L))
                return res/(U*U*V*V)
            for y in (0,1):assert s.cancel(residue(spin[y][0],1))==0
            assert s.cancel(residue(reg[0][0],0))==0
            xi=residue(reg[1][0],0)
            alpha,beta=L[5][1:]
            assert s.cancel(xi/(4+2*alpha)/(2+2*beta)-expected[k]/96)==0
            if expected[k]:
                out[f'theta={theta},swap={swap},pair={k}']=dict(W=0,Y=str(s.factor(xi)),alpha=alpha,beta=beta)
    return out
if __name__=='__main__':
    v=leading()
    print('nonzero corners',len(v))
    (ROOT/'results/v4b_leading.json').write_text(json.dumps(v,indent=2)+'\n')
