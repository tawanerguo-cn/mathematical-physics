"""Leading energy-face bubble, rho-pole of the mixed S descendants."""
from v20rfamix_base import rows,denominator,Counter,results,json
from v20kq import expgen
from flint import fmpq_series as Rat,ctx,fmpq as Q
from functools import lru_cache
import sympy as s
ctx.cap=16
b=Rat([0,1])
@lru_cache(None)
def gamma(a,u):
    r=Rat([1])
    for i in range(1,a):r*=i+u*b
    for i in range(a,1):
        if not i:return None
        r/=i+u*b
    return r
def scaled(a,u):
    r=Rat([1])
    for i in range(1,a):r*=i+u*b
    for i in range(a,1):r/=i+u*b if i else u
    return r,-int(a<=0)
@lru_cache(None)
def pair(x,y,r,s0,d):
    A=2+x+d;B=2+y+d;C=3+x+y+d;D=1+s0
    v=Rat([8*((-1)**(d%2))]);p=-2
    for a,m in ((A,4),(B,4),(C,6),(D,2)):
        f,l=scaled(a,m);v*=f;p+=l
    for a,m in ((A+B,8),(C+D,8)):
        f,l=scaled(a,m);v/=f;p-=l
    return p,v/(1+b)
def compute():
    data=Counter();T=Counter()
    for I,J,n,L in rows('S'):
        if I!=(7,15):continue
        assert not J
        for c,j,X,D,t,v,r in L:
            order=X[2]+1-sum(D)
            if order>0 or D[4]>=0 or r:continue
            assert D[4]==-1 and D[1]+D[3]+order>=0
            if D[1]+D[3]+order>0:continue
            assert order==0 and D[1]==D[3]==0
            data[c,j,X,D[0]+D[2]]+=Q(t,v)
    for (c,j,X,d),u in data.items():
        p,V=pair(*X,d)
        V=V*u/denominator('S',b)
        for i in range(-p-j+1):T[c,p+j+i]+=V[i]
    G=expgen(lambda m:1+2**m+2*(-4)**m+(-6)**m+(-2)**m-2*(-8)**m,7)
    return {c:{k:s.expand(sum(s.Rational(str(T[c,j]))*G[k-j] for j in range(-7,k+1)))for k in range(-7,1)}for c in sorted(set(x[0]for x in T))}
if __name__=='__main__':
    W=compute();print(W)
    (results/'v20rfseven_residue.json').write_text(json.dumps(W,indent=1,default=str)+'\n',encoding='utf8')

