"""Fixed-energy angular Gram identities for the 126 unresolved FAf rows."""
import sympy as q
from functools import lru_cache
from collections import defaultdict,Counter
from v20endFAsplit import split60,results
from flint import fmpq as Rat
x,y,r,s,E,U,R,F,Z,A,T,W,H,b=q.symbols('x y r s E U R F Z A T W H b')
B=(1-b)*(1-2*b)*(1-3*b)
alpha=b*(1+b)*(2*b**2+5*b+1)*(1-2*b)/2
mons=(x,y,r,s,E,U,R,F,Z,A,T,W,H,b)
X0=(x,y,r,s);D0=(E,U,R,F,Z)
def evaluate(X,p):
    return q.prod(a**n for a,n in zip(X,p)if n)
@lru_cache(None)
def data(i):
    return [(j,X,D,q.Rational(str(v)))for p,Y in split60(4)[0].items()if 1+3*i in p for j,X,D,v,_ in Y]
@lru_cache(None)
def chart(i):
    P,Q=(H,(T-x*r*E-x*H)/r)if i==0 else ((T-x*r*E-r*H)/x,H)
    N=(W-T-A+x*r*E)/y
    K=(A-x*r*E-x*y)/(r*y)
    D=(E,P/s,K,N/s,Q/s)
    M=1+E-K
    G=q.expand(4*s*E*P+M*(s+P-N)*(s*E+P-Q)-(s*E+P-Q)**2-s*M**2*P-E*(s+P-N)**2)
    return D,G
def cut(p):
    return q.factor(p.subs(dict.fromkeys((s,A,T,W,H),0)))
@lru_cache(None)
def rows(i):
    D,G=chart(i)
    N=q.expand(sum(v*b**j*evaluate(X0,X)*evaluate(D,d)*s*H for j,X,d,v in data(i)))
    assert not N.has(s)
    return N
def ibp(i,m):
    G=chart(i)[1]
    return q.expand(m*E**(m-1)*G+b*E**m*G.diff(E))
@lru_cache(None)
def lower(i):
    N=rows(i)
    lead=cut(N)
    print('cut',i,lead)
    C=-x*(b+1)*(r+x+y)/(2*r*E)*((b+(4 if not i else 0))*E**2*r**2+(12 if not i else 4)*E*r*y+8*y**2)
    assert q.expand(lead-C)==0
    V=q.expand(lead*B);I={}
    for m in ([-2,-1]if not i else [-2,-1,0]):
        G=q.expand(cut(ibp(i,m)))
        k=m+1 if i or m==-2 else 1
        c=q.factor(V.coeff(E,k)/G.coeff(E,k))
        print(m,c)
        I[m]=c
        V=q.expand(V-c*G)
    assert q.expand(V-(0 if i else alpha*x*y*(r+x+y)))==0
    L=q.expand(B*N-sum(c*ibp(i,m)for m,c in I.items())-(alpha*x*y*sum(X0) if not i else 0))
    return L
A0=x*r*E+x*y+r*y*R
T0=x*r*E+x*s*U+r*s*Z
W0=A0+T0-x*r*E+y*s*F
@lru_cache(None)
def back(i,a,t,w,h):
    return list(exponents(evaluate((A0,T0,W0,s*(U if not i else Z)),(max(a,0),max(t,0),max(w,0),h))))
def exponents(expr):
    for term in q.Add.make_args(q.expand(expr)):
        if not term:continue
        p=term.as_powers_dict()
        X=tuple(int(p[g])for g in mons)
        v=term.as_coeff_Mul()[0]
        assert v*evaluate(mons,X)==term
        yield X,Rat(str(v))
@lru_cache(None)
def dispatch():
    out=defaultdict(lambda:defaultdict(Rat))
    for i in (0,1):
        D=lower(i)
        for p,k in exponents(D/(s*H*A*T*W)):
            X=p[:4];d=p[4:9];a,t,w,h,j=p[9:]
            I=tuple(m for m,v in zip((7,13,15),(a,t,w))if v<0)
            for P,u in back(i,a,t,w,h):
                xx=tuple(r0+r1 for r0,r1 in zip(X,P[:4]))
                dd=tuple(r0+r1 for r0,r1 in zip(d,P[4:9]))
                angles=tuple(l for l,n in enumerate(dd)if n<0)
                assert sum(xx)==2*len(I)-5,(I,xx,dd)
                out[I,angles,()][j,xx,dd]+=u*k
    return {k:[(j,x,d,z,60)for (j,x,d),z in sorted(V.items())if z]for k,V in out.items()if any(V.values())}
def report(T):
    for k,V in sorted(T.items()):
        print(k,len(V),min(d[0]for j,x,d,z,_ in V),min(x[3]-d[1]-d[3]-d[4]for j,x,d,z,_ in V),Counter((d[0],d[1],d[3],d[4])for j,x,d,z,_ in V).most_common(3),flush=True)
def save():
    import json
    tab=dispatch();report(tab)
    items=[(k,[(j,x,d,str(z))for j,x,d,z,_ in V]) for k,V in sorted(tab.items())]
    (results/'v20jetdbl_over_rows.json').write_text(json.dumps(items,separators=(',',':'))+'\n',encoding='utf8')
def read():
    import json
    items=json.loads((results/'v20jetdbl_over_rows.json').read_text(encoding='utf8'))
    return {tuple(map(tuple,k)):[(j,tuple(x),tuple(d),Rat(z),60)for j,x,d,z in V]for k,V in items}
if __name__=='__main__':save()

