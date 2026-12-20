"""Direct small-angle series in z,delta at fixed projective points, independent of angular()."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfourzero import *
from math import factorial,prod
from functools import lru_cache
from v20r00_taylor import masks
def mon(values,key):
    return prod((x**int(k)for x,k in zip(values,key)if k),start=Q(1))
def at_point(T,N,E,piv,coords):
    order=max(-p[0]for c,p,V,u in T)
    assert 0<=order<=3
    cap=len(N)+4
    B=Series([0,1],prec=cap);one=Series([1],prec=cap)
    # The first three chart variables are independent positive odds.
    chart,pivot=divmod(piv,len(N));assert chart<3
    f,t,p=coords[:3];g=iter(coords[3:])
    al=tuple(Q(1)if j==pivot else next(g)for j in range(len(N)))
    x,y,m=tuple(a/((1+f)*(1+p))for a in ((p*f,p,1+f),(1+f,p,p*f),(p,1+f,p*f))[chart])
    jac=p/((1+f)**2*(1+t)**2*(1+p)**3);t=t/(1+t);H=sum(al)
    class Jet:
        def __init__(self,items):self.j=items if isinstance(items,dict)else {(0,0):items}
        def __add__(self,q):
            if not isinstance(q,Jet):q=Jet(q)
            L=self.j.copy()
            for k,v in q.j.items():L[k]=L.get(k,0)+v
            return Jet(L)
        __radd__=__add__
        def __neg__(self):return self*(-1)
        def __sub__(self,y):return self+(-y)
        def __rsub__(self,y):return -self+y
        def __mul__(self,q):
            if not isinstance(q,Jet):return Jet({k:v*q for k,v in self.j.items()})
            L={}
            for (a,h),v in self.j.items():
                for (l,r),w in q.j.items():
                    k=(a+l,h+r)
                    if 2*k[0]+k[1]<=2*order:L[k]=L.get(k,0)+v*w
            return Jet(L)
        __rmul__=__mul__
        def power(self,q):
            a=Q(self.j.get((0,0),Q(0)))
            if not a:
                assert isinstance(q,int)and q>=0
                return prod([self]*q,start=Jet(Q(1)))
            t=(self-a)*(Q(1)/a)
            v=Jet(Q(1));L=v
            for k in range(1,2*order+1):
                v=v*t*((q+1-k)/Q(k));L=L+v
            if isinstance(q,int):return L*(a**q)
            assert a==1
            return L
    z=Jet({(1,0):Q(1)});d=Jet({(0,1):Q(1)})
    r=m+z*(x*y)
    Z=z*r*(1-z*x).power(-1)*(1-z*y).power(-1)
    V=t+Z*(1-2*t)+d
    edges={3:z*(x*y),5:(1-z*y)*(x*t),9:(1-z*y)*(x*(1-t)),6:(1-z*x)*V*y,10:(1-z*x)*(1-V)*y,12:r}
    M={s:sum((a for k,a in edges.items()if s&k==k),Jet(Q(0)))for s in range(1,16)}
    F=sum((M[N[i]^N[j]]*(al[i]*al[j])for i in range(len(N))for j in range(i)),Jet(Q(0)))
    F0=F.j[0,0]
    MS=(1-z).power(B)*(r*(1/m)).power(B)
    A=Z*(1-Z)*(4*t*(1-t))
    av=[Jet(Q(1))]
    for l in range(1,order+1):av.append(av[-1]*A*((Q(l)-Q(1,2))/(l+B)))
    def average(P):
        h=Jet(Q(0))
        for (a,r),q in P.j.items():
            if r%2==0:h=h+Jet({(a,0):q})*av[r//2]
        return h
    @lru_cache(None)
    def loopfactor(u):
        ratio=B*1
        if u>=1:
            for h in range(1,u):ratio*=h-B
        else:
            ratio=-one
            for h in range(u,0):ratio/=h-B
        return MS*(F*(1/F0)).power(B-u)*(F0**(-u)*ratio)
    @lru_cache(None)
    def edgepower(m,n):return M[m].power(n)
    @lru_cache(None)
    def angular_direct(P,u):
        G=Jet((x*y)**(P[0]+2))
        for s,t0 in zip(masks[1:],P[1:]):
            if t0:G=G*edgepower(s,t0)
        return average(G*loopfactor(u))
    reduced=defaultdict(Poly)
    for (c,P,V,u),w in T.items():
        reduced[c,P,u]+=w*(mon(al,V)*H**(2*u-len(N)-sum(V)))
    expected=defaultdict(lambda:Series([0],prec=cap))
    for (c,P,u),w in reduced.items():
        if not w:continue
        jet=angular_direct(P,u)
        for n in range(P[0],1):
            expected[c,n]+=jet.j.get((n-P[0],0),0)*Series(w.coeffs(),prec=cap)*jac
    W=Pack(N,E,piv,cap-1)
    values=[sum(mon(coords,p)*v for p,v in k)for k in W.X.keys]
    count=0;rows=[]
    for c in sorted(set(k[0]for k in T)):
        for col,n in load(root/f'pack_{c}.json'):
            A=restore(root/f'pack_{col}_{n}.gz')
            v=Series([0],prec=cap)
            for k,w in A.items():v+=Series(w.entries(),prec=cap)*mon(values,k)
            d=v-expected.pop((col,n),Series([0],prec=cap))
            assert not d.length(),(col,n,d)
            rows.append([col,n,len(A)]);count+=cap
    assert not any(q.length()for q in expected.values())
    return dict(coordinates=list(map(str,coords)),packed=rows,exact=count)
def main():
    N,E,ids,plan=params();T=getraw();allpts=[]
    for num in (2,4):
        V=tuple(Q(num+i,num+1+2*i)for i in range(len(N)+2))
        A=at_point(T,N,E,plan[2],V);allpts.append(A);status(A)
    obj=load(outpath)
    assert obj['ids']==ids and obj['N']==list(N)and obj['E']==list(E)
    assert not any(s.sympify(x).free_symbols for c,n,h,b,x in obj['terms'])
    save(results/'v20rfourzero_check.json',dict(group=62,points=allpts,
        raw_sha256=sha256((root/'raw62.gz').read_bytes()).hexdigest(),
        result_sha256=sha256(outpath.read_bytes()).hexdigest()))
if __name__=='__main__':main()
