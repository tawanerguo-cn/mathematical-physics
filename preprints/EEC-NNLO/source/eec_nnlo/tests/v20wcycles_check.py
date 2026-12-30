"""The EFZ reduction in v20wcycles.md. All checks use exact rational functions."""
import sympy as sp, json, hashlib
from pathlib import Path
res=Path(__file__).resolve().parents[1]/'results'
def read(x):return json.loads((res/('v20'+x+'.json')).read_text(encoding='utf8'))
def coverage(A):
    from itertools import combinations,product
    D={tuple(map(tuple,w['key']))for w in A}
    edges=(5,9,6,10,12)
    ans=[]
    for m in (0,3,12,13):
        for r in range(3):
            for p in combinations((0,3,4),r):
                for a,b in product(range(2),repeat=2):
                    def perm(mask):return sum(1<<(i^(a if i<2 else b))for i in range(4)if (mask>>i)&1)
                    g=tuple(sorted(edges.index(perm(edges[i])) for i in p))
                    h=[k for k in D if not k[0] and k[1]==g and (not m or perm(m)in k[2])]
                    if h:
                        ans.append((m,p,a,b,min(h)))
                        break
                else:raise AssertionError((m,p))
    return ans
import sympy as sp
x,y,r,s,W,a,d,g,t,T=sp.symbols('x y r s W a d g t T')
c=W-x*y-a-d-g-t
A=y*r;B=x*s
E,U,R,F,Z=a/(x*r),t/B,c/A,d/(y*s),g/(r*s)
gram=4*E*U-(E+U-Z)**2-U*(1+E-R)**2-E*(1+U-F)**2+(E+U-Z)*(1+E-R)*(1+U-F)
G=sp.cancel((x*y*r*s)**2*gram)
assert sp.denom(G)==1 and sp.Poly(G,t).degree()==3 and G.coeff(t,3)==A-B
C=G.subs({a:0,d:0,g:0});H=W-x*y
assert sp.expand(C-t*(H-t)*(A*B-A*t-B*(H-t)))==0

def check_gram():
    L=A-B
    def D(f):return sp.diff(f,y)+sp.diff(f,r)-sp.diff(f,x)-sp.diff(f,s)
    S=x+y+r+s
    assert D(S)==0 and D(L)==S
    # Remainder beyond either leading term has degree <= h+1.
    assert sp.degree(G-L*t**3,t)<=2 and sp.degree(D(G)-S*t**3,t)<=2
    h,b,R0,R1=sp.symbols('h b R0 R1')
    top=h*(R0/h)-3*L*R1/h
    aux=3*R1/(h*(h+3*b))
    assert sp.cancel(top+(h+3*b)*L*aux)==R0
    # Rational-weight derivative and exact divergence identities.
    z=sp.Symbol('z')
    u=t**3*z+(2+z**2)*t**2+(3-z)*t+5
    for i in (1,2,7,23):
        weight=(3*z**2-1)/(1+z**2)**2
        v=t**i*weight/i
        w=t**i*3*sp.diff(weight,z)/(i*(i+3*b))
        expected=weight*t**(i-1)*sp.diff(u,z)-sp.diff(weight,z)*t**i*sp.diff(u,t)/i+u*sp.diff(w,t)+b*w*sp.diff(u,t)
        assert sp.degree(sp.cancel(expected-weight*t**(i+2)).as_numer_denom()[0],t)<=i+1
        for beta in (1,2):
            div=(sp.diff(u**beta*sp.diff(v,t),z)-sp.diff(u**beta*sp.diff(v,z),t))/beta+sp.diff(u**beta*w.subs(b,beta),t)
            assert not sp.cancel(div-u**(beta-1)*expected.subs(b,beta))
    return len(sp.Add.make_args(G))

def check_q():
    X,Y,Z,p,q,h=sp.symbols('X Y Z p q h')
    S=sp.Matrix([[X,p,q],[p,Y,h],[q,h,Z]])
    P=S.det()
    xy=(X,Y,Z)
    assert sp.Matrix([P,Y*Z-h*h,Z]).jacobian(xy).det()==sp.expand(Z*(Y*Z-h*h))
    d=sp.Symbol('d')
    assert sp.expand((S+d*sp.ones(3)).det()-P-d*sum(S.adjugate()))==0
    # Matrix in the vertex basis, with the D03-D13 source applied before substituting c=Y+Z-g.
    X,Y,Z,C,a,c,g=sp.symbols('X Y Z C a c g')
    U=X*Y-Z**2; L=(C+c)*Y-c**2; N=a*Y-c*Z
    M=sp.Matrix([[C+c,-a,-c],[-a,X,Z],[-c,Z,Y]])
    F=M.det()
    assert sp.cancel(F-(L*U-N**2)/Y)==0
    h=sp.cancel(sp.diff(sp.log(F),c,2)/U)
    r0=-2*Z**2/(Y*N**2)
    ri=(2*L+(Y-2*c)**2)/(Y*L**2)
    assert sp.cancel(h*U/Y).subs(X,Z**2/Y).cancel()==r0.cancel()
    assert sp.cancel(sp.limit(h*X,X,sp.oo)+ri)==0
    L0=sp.expand(L.subs(c,Y+Z-g))
    N0=sp.expand(N.subs(c,Y+Z-g))
    assert L0==sp.expand((C+g-Z)*Y-(Z-g)**2)
    assert N0==sp.expand((a-Z)*Y-Z*(Z-g))
    parts=[k.subs(c,Y+Z-g) for k in (r0,ri)]
    expected=[(-2/(Z-g)**2,0),(2/(Z-g)**2,-1/(C+g-Z)**2)]
    for r,(lo,high)in zip(parts,expected):
        assert sp.cancel(sp.limit(r*Y,Y,0)-lo)==0
        assert sp.cancel(sp.limit(-r*Y,Y,sp.oo)-high)==0
    return len(parts)
def main():
    d=read('rfcycleall')
    ix=[w for w in d['inputs']if 13 not in w['I']and len(w['edges'])==3]
    assert all(min(w['gaps'])>=0 for w in ix)
    r=coverage(read('rfglobal_paths'))
    assert len(r)==28
    val=dict(rows=sum(i['rows']for i in ix),gram_terms=check_gram(),q0_residues=check_q(),
             descendants=r,sha256={k:hashlib.sha256((res/f'v20{k}.json').read_bytes()).hexdigest()for k in ('rfglobal_paths','rfcycleall')})
    (res/'v20wcycles.json').write_text(json.dumps(val,indent=1)+'\n',encoding='utf8')
    print({k:v for k,v in val.items()if type(v)==int},len(r))
if __name__=='__main__':main()
