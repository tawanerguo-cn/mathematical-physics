"""Remove J7 at the simultaneous cut, using a fixed-angle determinant derivative.

The output retains (4+7b) on the left and omits the two simple edge masters.
"""
from v20endFAang import groups,Q,results
from flint import fmpq_mpoly_ctx
from collections import Counter,defaultdict
from functools import lru_cache
import json
L=8
K=fmpq_mpoly_ctx.get(('x','y','r','s','E','A','T','W','H','b'))
x,y,r,s,E,A,T,W,H,b=K.gens()
# The second set of variables occupies the A,T,W,H slots.
R,U,F,Z=A,T,W,H
D=x*y*r
scale=x**L*y**L*r**L*s**L
J=x+y+r
S=J+s
A0=x*r*E+x*y+r*y*R
T0=x*r*E+x*s*U+r*s*Z
W0=A0+T0-x*r*E+y*s*F
def common(c):
    return (-2*(1+b)*(b**2-b+2),(1+b)**3,K.constant(0))[c]

@lru_cache(None)
def chart(i):
    P,Q0=(H*D,(T-x*r*E-x*H)*x*y)if not i else ((T-x*r*E-r*H)*y*r,H*D)
    N=(W-T-A+x*r*E)*x*r
    Rn=(A-x*r*E-x*y)*x
    M=(1+E)*D-Rn
    G=4*s*E*P*D**2+M*(s*D+P-N)*(s*E*D+P-Q0)-(s*E*D+P-Q0)**2*D-s*M**2*P-E*(s*D+P-N)**2*D
    return Rn,N,(Q0 if not i else P),G
@lru_cache(None)
def original(i):
    return x,y,r,s,E,A0,T0,W0,s*(Z if i else U),b
@lru_cache(None)
def shift(a,h,t,z):
    return x**(L+a)*y**(L+h)*r**(L+t)*s**(L+z)
def numerator(i,c):
    Rn,N,M,G=chart(i)
    V=[K.constant(0),K.constant(0)]
    for col,j,X,d,p,q in groups()[61][-1]:
        if col!=c or d[1+3*i]!=-1:continue
        a,h,t,z=X
        e,g,l,f,k=d
        m=g if i else k
        u=int(l<0)
        v=m+f+l+u
        assert e+1-u>=0 and l+u>=0
        V[u]+=Q(p,q)*b**j*shift(a-v,h-v,t-v,z+1-m-f)*E**(e+1-u)*M**m*N**f*Rn**(l+u)
    C=common(c)
    V=[(4+7*b)*p for p in V]
    # Replace y/(ER) by -yr/(xE)-r/R, equal on A=0. Both are s-independent.
    B=C*(-(4+8*b)*G+b*S*G.derivative(3))
    if not i:
        V[0]-=B*shift(-4,-2,-2,0)
        V[1]-=B*shift(-3,-3,-2,0)
    else:V[0]+=B*shift(-3,-2,-3,0)
    V[0]+=C*b*y*s**2*E*Rn**i*shift(-i,-i,-i,0)
    return V

def partitions(poly,order):
    for j in order:
        q=poly.subs({j:0})
        yield j,(poly-q)//K.gen(j)
        assert q+((poly-q)//K.gen(j))*K.gen(j)==poly
        poly=q
    yield -1,poly
def remainder(V):
    P,Q0=V
    # R=-(x/r+x E/y)+A/(yr). Divide Q0 by its A=0 value of R in E.
    # The off-cut correction proportional to A contains only a single R pole.
    q=K.constant(0)
    r0=K.constant(0)
    for (a,h,t,z,e,v,w,k,m,j),p in Q0.terms():
        a,h,t,z,e,v,w,k,m,j=map(int,(a,h,t,z,e,v,w,k,m,j))
        assert v==w==k==m==0
        assert t>=e and a>0
        f=p*x**a*y**h*s**z*b**j
        r0+=f*r**(t-e)*(-y)**e
        for n in range(e):
            q-=p*x**(a-1)*y**(h+1)*s**z*b**j*r**(t-n)*(-y)**n*E**(e-1-n)
    assert (D*Q0)==(D*r0+q*(-x*r*E-x*y)*x)
    # Q0/R=q+r0/R−q A/(yr R)
    Q1,rem=divmod(P+E*q,J)
    assert not rem,('E',len(rem))
    Q2,rem=divmod(r0,J)
    assert not rem,('R',len(rem))
    reduceA,rem=divmod(-q,y*r)
    assert not rem
    return Q1,Q2,reduceA

def output(c,order=(8,7,6,5)):
    out=defaultdict(lambda:defaultdict(Q))
    for i in (0,1):
        V=numerator(i,c)
        def emit(g,p,which):
            if not p:return
            Jk=(7,) if g!=-1 else ()
            I=tuple(n for j,n in zip((5,6,7),(7,13,15))if j!=g)
            for (a,h,t,z,e,l,u,f,k,j),v in p.terms():
                a,h,t,z,e,l,u,f,k,j=map(int,(a,h,t,z,e,l,u,f,k,j))
                X=(a-L,h-L,t-L,z-L-int(g!=8))
                d=(e-1+which,u-int(i==0 and g!=8),l-which,f,k-int(i==1 and g!=8))
                assert sum(X)==2*len(I)+len(Jk)-5,(X,d,Jk,I)
                edge=tuple(j for j,e in enumerate(d)if e<0)
                out[I,edge,Jk][j,X,d]+=v
        W=[]
        for u,p in enumerate(V):
            for j,h in partitions(p,order):
                if j==-1:W.append(h)
                elif h:emit(j,h.compose(*original(i)),u)
        P,Q0,A1=remainder(W)
        emit(-1,P,0)
        emit(-1,Q0,1)
        emit(5,A1,1)
    return {k:[(j,X,d,v,61)for (j,X,d),v in sorted(Y.items())if v]for k,Y in sorted(out.items())if any(Y.values())}
def report(D):
    for key,V in D.items():
        print(key,len(V),'m3',min(X[3]-d[1]-d[3]-d[4]for _,X,d,_,_ in V),
              Counter(d for _,_,d,_,_ in V).most_common(4),flush=True)
    print('total',sum(map(len,D.values())),flush=True)
def save(c,order=(8,7,6,5)):
    D=output(c,order)
    report(D)
    data=[(k,[(j,X,d,str(v))for j,X,d,v,_ in V])for k,V in D.items()]
    (results/f'v20endFAJ7_rows_{c}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    return D
def read(c):
    data=json.loads((results/f'v20endFAJ7_rows_{c}.json').read_text(encoding='utf8'))
    return {tuple(map(tuple,k)):[(j,tuple(X),tuple(d),Q(v),61)for j,X,d,v in V]for k,V in data}
if __name__=='__main__':
    import sys
    for c in sys.argv[1:]:save(int(c))
