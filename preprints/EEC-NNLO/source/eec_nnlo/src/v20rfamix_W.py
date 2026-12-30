"""Conversion of r^rho to W^(-rho) through the first subleading common-angle face."""
from v20rfamix_ang import blocks,zero0,one,b,rf,Q,defaultdict,results
from v20endFAresW import ring,Mat,Set,add,eye,mult,gamma_ratio,action,mzv
from math import factorial as fac
import json

# Keys (D,P,A,R,S,1+R,1+S,sigma). A=R+(1+R)*D.
D=(1,0,0,0,0,0,0,0)
P=(0,1,0,0,0,0,0,0)
A=(0,0,1,0,0,0,0,0)
R=(0,0,0,1,0,0,0,0)
S=(0,0,0,0,1,0,0,0)
C=(0,0,0,0,0,1,0,0)
J=(0,0,0,0,0,0,1,0)
Sigma=(0,0,0,0,0,0,0,1)
def plus(*v):return tuple(map(sum,zip(*v)))
def neg(v):return tuple(-i for i in v)
def minus(*v):return neg(plus(*v))

def taylor(k,J7,J13,l,X,d):
    # Z pole required. Terms containing additional powers of Z are scaleless.
    n=sum(d)-X[2]-k-1
    if n<0:return
    assert n<=1,n
    x=(d[0]+d[2],d[1]+d[3]-k-1,-1,X[1]+2,X[3]-k,-k-J7,-J13,-5-l)
    assert x[1]>=n,(X,d,n,x)
    if not n:
        yield x,one
        return
    for j,m in ((d[2],neg(D)),(d[3],neg(P)),(-1,plus(R,neg(A))),
                (-1,plus(D,minus(S,P))),(-k,plus(A,minus(S,P,C))),
                (-k,plus(R,minus(P,C))),(-J7,neg(C)),(-J13,neg(J)),
                (-5-l-8*b,neg(Sigma))):
        if j:yield plus(x,m),j
    forms=[(d[2],neg(D),0),(d[3],neg(P),1),(-1,plus(R,neg(A)),0),(-k,plus(R,minus(P,C)),1)]
    for a,(i,u,f)in enumerate(forms):
        for c,(j,v,g)in enumerate(forms[:a+1]):
            w=one*Q(2*i*(j-int(c==a)),1+int(c==a))/(one+b)
            if not w:continue
            if f==g:yield plus(x,u,v,P if f else D),w
            else:
                yield plus(x,u,v,D),w/2
                yield plus(x,u,v,P),w/2

def density(color):
    R0,S0=ring().gens()[:2]
    K={}
    for f,n in ((R0,4),(S0,2),(1+R0,-2),(1+S0,0),(1+R0+S0,-8)):
        add(K,f,eye(1),n)
    Z=Set(K)
    A0=defaultdict(zero0)
    for (k,J0,l,X,d),w in blocks(color).items():
        if d[-1]!=-1:continue
        for (i,j,m,r,s,c,g,a),v in taylor(k,J0.count(7),J0.count(13),l,X,d):
            p=-m
            if p==0:continue # No A denominator, hence no scale in the v integral.
            assert j>=0 and p>=1,(i,j,m,X,d,w,v)
            f=fac(j)/rf(1+2*b,j)*(-1)**((i+j)%2)*rf(-2*b-i-j,p-1)/fac(p-1)
            t,q=Z.product(((R0,r+i+j+1-p),(S0,s),(1+R0,c-1-i-j),(1+S0,g),(1+R0+S0,a)))
            A0[q]+=v*w*f*t
    A0={k:Mat([[v[i]]for i in range(7)])for k,v in A0.items()if v}
    return K,A0

def evaluate(color):
    D0,W=density(color)
    pref=mult(gamma_ratio((-1,-2),(),6),[4*(-1)**j for j in range(7)])
    vals=[mult(pref,action(D0,W,order,mzv(6),6))for order in ((0,1),(1,0))]
    assert vals[0]==vals[1]
    data=dict(color=color,b=dict(zip(range(-5,2),map(str,vals[0]))),terms=len(W))
    (results/f'v20rfamix_W_{color}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(data,flush=True)
    return vals[0]
if __name__=='__main__':
    import sys
    for c in map(int,sys.argv[1:]):evaluate(c)
