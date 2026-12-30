"""All-order reduction of the top apparent weight of the double external Schwinger integrals."""
from v20rmvglobal_reduce import *
from math import comb
from hashlib import sha256
def dircheck():
    T=read('short')
    W={tuple(tuple(r[k])for k in ('N','I','R','B')):i for i,r in enumerate(T)}
    out=[];vv=Counter();indices=set();smaller=Counter()
    euler=read('euler')['entries']
    for (N,I,R,B),i in W.items():
        if len(I)!=4 or len(B)!=2:continue
        assert B[0]in (5,6)and B[1]in (6,7)
        m=W[N,I,R,B[1:]]
        y=physical(N,I,R,B);Z1,Z2=y['axes'][-2:]
        assert (Z1,Z2)==a[5:7]
        x,y0=a[:2]
        A,D=[p for p,v in y['slope'][-2:]]
        Y=x if B[0]==5 else y0
        L=y0 if B[1]==6 else x+y0
        assert A.derivative(5)==Y and A.derivative(6)==L
        assert all(not p.derivative(5)and not p.derivative(6)for p in y['conditions']if p not in (A,D))
        V=L*Z2+Y*Z1
        def diff(X):
            return Y*X.derivative(6)-L*X.derivative(5)
        assert not diff(A) and not diff(V) and diff(D)
        z=physical(N,I,R,B[1:])
        vals=z['conditions']
        args=[v if j!=6 else a[5]for j,v in enumerate(a)]
        assert all(p.subs({names[5]:0}).compose(*args)==q for p,q in zip(y['conditions'],vals,strict=True))
        assert all(s or ok for v,s,ok in audit(z))
        em=bool(euler[str(i)][0]['euler']);en=bool(euler[str(m)][0]['euler'])
        smaller[str((em,en))]+=1
        indices.add(m);out.append(dict(i=i,face=m,B=B,derivative=str(diff(D))))
        vv[B]+=1
    assert len(out)==26
    return out,smaller,indices,vv
def monomials():
    x,y,u,v=a[:4]
    hits=0
    for Y,L in ((x,y),(x,x+y),(y,x+y)):
        V=Y*u+L*v
        for n in range(9):
            for m in range(9-n):
                F=sum(Q(comb(n,k)*(-1)**k,m+k+1)*V**(n-k)*L**k*v**(m+k+1)for k in range(n+1))
                assert not F.subs({'d':0})
                assert Y*F.derivative(3)-L*F.derivative(2)==Y**(n+1)*u**n*v**m
                assert F.subs({'c':0})==Q(1,(m+n+1)*comb(m+n,m))*L**n*v**(n+m+1)
                hits+=1
    return hits
if __name__=='__main__':
    records,smaller,indices,M=dircheck()
    n=monomials()
    v=dict(cases=records,face_classes=smaller,face_count=len(indices),monomial_identities=n,
           digest=sha256((results/'v20rmvglobal_euler.json').read_bytes()).hexdigest())
    save('weight',v)
    print(n,M,smaller,len(indices))
