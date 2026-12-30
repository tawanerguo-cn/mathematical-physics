"""Fixed-mass angular shift with no spectator factors.
Compare to the full edge expansion at generic rational configurations.
"""
from collections import defaultdict
from functools import lru_cache
from flint import fmpq as Q, fmpq_poly as Poly
import json
from v20rftwin import groups,results,inputs
from v20rfour import base_rows

b=Poly([0,1])
one=Poly([1])
def choose(a,n):
    w=one
    for j in range(n):w=w*(a-j)/(j+1)
    return w
@lru_cache(None)
def shift(N,j,J):
    """List (deg p, deg d, extra E_Y, extra E_X, b-polynomial).
    An additional factor (1-q)^-(N+j-3) (1-Y)^u (1-X)^v is understood.
    """
    n=N+j-3
    if n<0:return ()
    p=1+N+3*b;v=-5-N-8*b
    m=J.count(13);r=J.count(14)
    out=[]
    for u in range(n+1 if m else 1):
        for h in range(n-u+1 if r else 1):
            for l in range(n-u-h+1):
                for i in range(n-u-h-l+1):
                    k=n-u-h-l-i
                    a=choose(p,i)*choose(p,k)*choose(v,l)*choose(-m,u)*choose(-r,h)
                    if a:out.append((n-i,n-k,u,h,a))
    return tuple(out)

def evaluate(N,points):
    configs=[]
    for f,s in points:
        a=tuple(Q(x,sum(f))for x in f)
        e=tuple(Q(x,sum(s))for x in s)
        Z=e[0];X=sum(e[:3]);Y=Z+e[3]+e[4]
        q=1-Z/(X*Y)
        configs.append((a,e,X,Y,q))
    @lru_cache(None)
    def weight(ix,k,J,x,D):
        a,e,X,Y,q=configs[ix]
        z=e[0]
        G=(z/(a[0]*a[1]))**(k-1)
        for j,h in enumerate(x):G*=a[j]**(h+int(j<2))
        for t,(i,l),s in zip(D,((0,2),(0,3),(1,2),(1,3),(2,3)),e[1:]):
            G*=(s*a[0]*a[1]/(z*a[i]*a[l]))**t
        return G/((1-X)*(1-Y)*(1-a[1])**J.count(13)*(1-a[0])**J.count(14))
    def sum_input(k,J,T):
        data=defaultdict(dict)
        for c,m,x,D,n,d in T:data[c,tuple(x),tuple(D)][m]=Q(n,d)
        T0=defaultdict(Poly)
        for (c,x,D),A in data.items():
            v=Poly([A.get(i,0)for i in range(max(A)+1)])
            for ix in range(len(configs)):T0[ix,c]+=v*weight(ix,k,J,x,D)
        weight.cache_clear()
        return T0
    source=defaultdict(Poly)
    for j,I,J,T in base_rows(3-N):
        if I not in groups:continue
        k=I.count(15)
        for (ix,c),v in sum_input(k,J,T).items():
            a,e,X,Y,q=configs[ix]
            p=a[0]/X;d=a[1]/Y
            GY=(1-Y)/(1-a[1]);GX=(1-X)/(1-a[0])
            C=sum((coef*p**i*d**t*GY**u*GX**h for i,t,u,h,coef in shift(N,j,J)),Poly())
            source[ix,k,J,c]+=C*v/(1-q)**(N+j-3)
    dest=defaultdict(Poly)
    for I,J,T in inputs(N):
        k=I.count(15)
        for (ix,c),v in sum_input(k,J,T).items():
            dest[ix,k,tuple(sorted(set(J))),c]+=v
    keys=sorted(set(source)|set(dest))
    for t in keys:assert source[t]==dest[t],(t,source[t]-dest[t])
    return [[key,list(map(str,source[key].coeffs()))]for key in keys]
def run(N):
    pts=[([3,4,2,6],[3,4,2,5,7,9]),([5,6,8,4],[4,5,7,9,8,11])]
    T=evaluate(N,pts)
    data=dict(N=N,coordinates='x0,x1,x2,x3 and s01,s02,s03,s12,s13,s23, normalized separately',points=pts,
              row_format='[(point,k,J support,color), polynomial in b in ascending order]',values=T,discrepancies=[])
    (results/f'v20rftwin_native_{N}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
    print(N,len(T),'exact polynomial comparisons')
if __name__=='__main__':run(1)
