"""Group 65. Compare every separated face against exact line derivatives in the original simplex."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfpent65 import *
from v20rayform import Set
from v20rayaudit import audit
from flint import fmpq_mpoly_ctx,fmpq_series
from functools import lru_cache
from math import factorial,prod
from hashlib import sha256
result=results/'v20rfpent65_check.json'
C=fmpq_mpoly_ctx.get(('h','b'))
h,b=C.gens()
def mon(z,k):
    return prod((v**i for v,i in zip(z,k)if i),start=Q(1))
def F(x,y,t,a):
    g,j,k,l,m=a
    return g*(x*t*k+(x+y)*t*l+m)+j*(y*t*l+(1-x)*m)+k*m*y*(1-t)
@lru_cache(None)
def beta_power(r):
    b0=fmpq_series([0,1],prec=8)
    a=b0 if r>0 else fmpq_series([-1],prec=8)
    if r>0:
        for j in range(1,r):a*=j-b0
    else:
        for j in range(r,0):a/=j-b0
    return a/((1+b0)*(2+b0))
def condense(D,X):
    # Evaluate the eight lab variables first. Keep the five alphas and b.
    x,y,t=X
    args=(x,y,1-x-y,t,1-t,x+y,1-x,1-y)
    out={}
    for a,(lo,p)in D.items():
        assert not any(lo[8:])
        q=p.subs(dict(zip('x y m t c P a d'.split(),args)))
        out[a]=q*mon(args,lo)
    return out
def oracle(D,X,alpha,i):
    x,y,t=X
    v=(y,-y,-x,x,Q(0))
    H=sum(alpha);alpha=[q/H for q in alpha]
    P=[u+h*z for u,z in zip(alpha,v)]
    den=F(x,y,t,alpha)
    assert F(x,y,t,P)==den+h*x*y*t
    ans=fmpq_series([],prec=8)
    for a,p in D.items():
        U=p.compose(*([C.constant(1)]*8+P+[b]),ctx=C)
        A=defaultdict(dict)
        for (k,j),q in U.terms():
            if j<8:A[int(k)][int(j)]=q
        for r,L in A.items():
            w=fmpq_series([L.get(i,0)for i in range(8)],prec=8)
            ans+=w*beta_power(a-r-1)*(factorial(r)*v[i]/(x*y*t)**(r+1)/den**(a-r-1))
    return ans/H**4
def source(A,D,Y):
    V=[sum(Q(q)*mon(Y,k)for k,q in v)for v in Set(D).keys]
    r=Poly()
    for k,w in A.items():r+=mon(V,k)*Poly(w.entries())
    return fmpq_series(r.coeffs(),prec=8)
def check(c,n,reps=1):
    for i in range(4):assert tile(c,n,i).exists()
    T=raw(c,n)
    status('parent check',c,n,len(T))
    P=pin.parent(NN,T,n)
    size=len(T)
    del T;gc.collect()
    coords=[]
    for r in range(reps):
        Y=[Q(k+2+3*r,k*2+3+r)for k in range(12)]
        f,t,p=Y[:3]
        X=(p*f/(1+p)/(1+f),p/(1+p)/(1+f),t/(1+t))
        J=p/((1+p)**3*(1+t)**2*(1+f)**2)
        coords.append((Y,X,J,condense(P,X)))
    del P;gc.collect()
    record=[]
    for i in range(4):
        A=restore(tile(c,n,i))
        _,_,pivot,axes=plans()[i]
        W=pin.Pack(pin.mask(NN,i),EE,pivot,7)
        rays=audit(W.D,A,list(axes),False)
        assert all(r or q>0 for v,r,q in rays)
        for Y,X,J,P in coords:
            al=Y[3:6]
            al.insert(pivot,Q(1));al.insert(i,Q(0))
            expected=oracle(P,X,al,i)*J
            got=source(A,W.D,Y)
            assert all(expected[j]==got[j]for j in range(8)),(c,n,i,expected,got)
        record.append(dict(face=i,packed=len(A),rays=len(rays),equal_b0_b7=True))
        status('point check',c,n,i,len(A),len(rays))
    return dict(source_rows=size,points=reps,faces=record)
def compare():
    D=read(result)if result.exists()else {}
    for c,n in sorted(tasks(),key=tasks().get):
        key=f'{c}_{n}'
        if key in D:continue
        if any(not tile(c,n,j).exists()for j in range(4)):continue
        D[key]=check(c,n,2)
        save(result,D);cacheclear();gc.collect()
    if final.exists():
        obj=read(final)
        assert len(obj['profiles'])==32
        assert sum(q['source_rows']for k,q in D.items()if k.endswith('_0'))==199063
        for i in range(4):
            v=[read(checkpt(c,-1,i))[0]for c in (0,1,2)]
            for y,m in zip(v[1:],(-s.Rational(3,2),s.Rational(1,2))):
                for j in set(y)|set(v[0]):
                    assert s.expand(s.sympify(y.get(j,'0'))-m*s.sympify(v[0].get(j,'0')))==0
        D['summary']=dict(source=sha256(rawpath.read_bytes()).hexdigest(),combined=sha256(final.read_bytes()).hexdigest(),
                          terms=len(obj['terms']),profiles=32,color_relations_minus1=True)
        numeric={}
        exact={(c,n,b):s.sympify(y)for c,n,h,b,y in obj['terms']if h==0}
        assert len(exact)==len(obj['terms'])==35
        for c,n in sorted(tasks()):
            face=[read(checkpt(c,n,j))[0]for j in range(4)]
            numeric[f'{colors[c]} {n}']={}
            for j in range(-7,1):
                want=exact.get((colors[c],n,j),s.S.Zero)
                assert s.expand(want-sum(s.sympify(a.get(str(j),'0'))for a in face))==0
                if want:numeric[f'{colors[c]} {n}'][str(j)]=str(s.N(want,30))
        D['summary']['decimal_30']=numeric
        save(result,D)
if __name__=='__main__':compare()

