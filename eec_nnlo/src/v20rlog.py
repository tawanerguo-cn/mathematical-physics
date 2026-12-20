"""Independent pole and logarithm identities, b = -epsilon, mu=Q.
Inputs are the complete m=2 branch, the bare-scheme VV (incl. its own UV)
and the UV insertion on T4. No m=1 or m=3 finite part is inferred here.
"""
from pathlib import Path
from math import factorial as fac
from functools import lru_cache
import json
import sympy as sp
from v20vseries import coefficient as vv,COLORS
from v20vseries_uv import coefficient as uv

res=Path(__file__).resolve().parents[1]/'results'
def read(name):return json.loads((res/('v20'+name+'.json')).read_text(encoding='utf8'))
const=(1,sp.zeta(2),sp.zeta(3),sp.zeta(2)**2)
zero=sp.S.Zero
def getQ(a):return sp.Rational(str(a))
@lru_cache(None)
def source(n):
    V=vv(n);U=uv(n)
    Y=V+U
    return {(c,t-4,j):sum((getQ(y)*z for y,z in zip(Y[t,i,j],const)if y),zero)
            for t in range(5)for i,c in enumerate(COLORS)for j in range(5)}
@lru_cache(None)
def middle(n):
    d=read('rpair')['powers'][str(n+3)]
    Y={(c,int(t)):sp.sympify(v)for c in COLORS for t,v in d[c]['Z'].items()}
    for a in ('r01_sum','r10_sum'):
        for c,k,l,t,v in read(a)['terms']:
            if k!=n:continue
            assert not l
            Y[c,t]=sp.expand(Y.get((c,t),zero)+sp.sympify(v))
    return Y
def projections(n,c):
    M=middle(n)
    V=source(n)
    def g(t,j):
        return sp.expand(V.get((c,t,j),zero)+M.get((c,t-j),zero)*sp.Rational(2**j,fac(j)))
    # g(t,j) multiplies b^t L^j, L=log(z).
    residual=[]
    logs={}
    branches={}
    for t in range(-6,-1):
        P3=sp.expand((g(t,0)-g(t+1,1))/2)
        P1=sp.expand(-P3-g(t,0))
        branches[t]=P1,P3
        for l in range(2,1-t):
            v=sp.expand(g(t+l,l)+(P1+3**l*P3)/fac(l))
            if t+l==0:logs[l]=v
            elif v:residual.append([t+l,l,v])
    return logs,residual,branches

weights=tuple(map(sp.Rational,('64/27','16/3','12','40/9','10','25/3','40/99')))
def every_branch(n,c):
    """Predict the pole coefficients with order at least three, from VV+UV only."""
    T=source(n)
    d={}
    for t in (-4,-3):
        g=[T[c,t+j,j]*fac(j) for j in range(3)]
        d[t]=tuple(sp.expand(x)for x in (
            (-6*g[0]+5*g[1]-g[2])/2,3*g[0]-4*g[1]+g[2],
            (-2*g[0]+3*g[1]-g[2])/2))
    return d
def y2(n,c):
    """The one nontrivial double-log component is the shared m=2 pole."""
    T=source(n)
    return sp.expand(T[c,0,2]-2*T[c,-1,1]+3*T[c,-2,0]/2-middle(n)[c,-2]/2)
def evaluate(n,c):
    if n not in (-1,0):raise NotImplementedError('complete middle branch needed')
    if c=='nf5':return sp.expand(sum(y2(n,k)*w for k,w in zip(COLORS,weights)))
    return y2(n,c)
def save():
    from v20closed import coefficient
    data={}
    checks=0
    for n in (-1,0):
        A={}
        for c in COLORS:
            L,R,P=projections(n,c)
            assert not R and all(not x for j,x in L.items()if j>2)
            assert y2(n,c)==L[2]
            assert n!=-1 or L[2]==coefficient(c,'small')[2]
            B=every_branch(n,c)
            for k,U in B.items():
                V=(P[k][0],middle(n)[c,k],P[k][1])
                assert all(sp.expand(x-y)==0 for x,y in zip(U,V))
                checks+=3
            A[c]=dict(log2=str(L[2]),numeric=str(sp.N(L[2],30)),
                required_b={str(k):list(map(str,(x,middle(n)[c,k],y)))for k,(x,y)in P.items()if k>=-4})
        y=evaluate(n,'nf5')
        A['nf5']=dict(log2=str(y),numeric=str(sp.N(y,35)))
        data[str(n)]=A
    out=dict(scope='Born a^3, mu=Q. Full log^2 z at n=-1 and 0. Required b poles of each bare RR+RV slope are consistency predictions, not a new direct integration.',
             colors=COLORS,slopes=[1,2,3],tests=checks,coefficients=data)
    (res/'v20rlog.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('checks',checks,data['0']['nf5'])
    return out
if __name__=='__main__':save()
