"""Check the four-body RR m=3 coefficients before transverse integration."""
from v20rfour import *
from v20rfour_fan import check_base,orbits
from flint import fmpq_series as Series,ctx
from itertools import zip_longest
import hashlib
def owners(I,p,J,c):
    if 15 not in I:
        if not I or len(set(I))==1:return 'one'
        return {(7,13):'native',(13,14):'twin',(7,11):'dbl'}[I]
    if I[0]==15:
        if p in ((1,2,4),(0,3,4),(0,1,2,3)):return 'cycles'
        return 'full'
    if I[1]==I[0]:return 'square'
    if I[1]!=15:
        return {(7,13):'cross',(13,14):'twin',(7,11):'dbl'}[I[:2]]
    if I[0]==7:
        return 'beam' if p in ((0,2),(0,1,2),(0,2,3)) else 'seven'
    assert I[0]==13
    return 'cycles' if p in ((0,3,4),(1,2,4)) else 'thirteen'

def jacob():
    """Invert z(t) independently at fixed rational transverse coordinates."""
    ctx.cap=14
    V=[Q(h,23)for h in (3,5,7,8)]
    P=[(0,0),(1,0),(2,3),(-2,1)]
    D=[sum((a-b)**2 for a,b in zip(P[i],P[j]))for i,j in ang]
    beta,rho=Q(2,7),Q(3,19)
    coordinates=(*V,*map(Q,D),beta,rho)
    def evalp(f):return sum(c*prod(r**int(t)for t,r in zip(k,coordinates)if t)for k,c in f.terms())
    e0,e1=map(evalp,B4);g=evalp(mass(15))
    def S(mask):return sum(v for i,v in enumerate(V)if mask>>i&1)
    def pow0(U,a):
        assert U[0]==1
        return (U.log()*a).exp()
    Z=Series([0,1])
    z0=Series([1])
    for _ in range(11):
        t=Z*z0
        z0=(1+t*e0)*(1+t*e1)/(1+t*g)
    t=Z*z0
    w=0
    for J in [(),(5,),(13,),(5,7),(5,13),(13,13),(12,13)]:
        W=(1+t*e0)*(1+t*e1)*pow0(1+t*g,-5*(1+beta)+rho)*t.derivative()/z0
        for k in J:W/=S(k)+t*evalp(mass(k))
        for j in range(-1,4):
            Y=W*pow0(z0,3*(1+beta)-j-rho)
            for N in range(3-j,5):
                n=N+j-3
                x=sum(evalp(U)/prod(S(k)for k in K)for K,U in shifts(N,n,J,True))
                assert x==Y[n],(x,Y[n],J,j,N)
                w+=1
    return w

def check():
    check_base()
    extra=json.loads((results/'v20rfour_fan.json').read_text(encoding='utf8'))
    K={str(tuple(sorted(set(q)|{15})))for q in orbits()if 15 not in q}
    assert set(extra)==K
    assert sum(len(v['normals'])for v in extra.values())==6312
    T=defaultdict(Counter);U=[]
    analytical=0
    for i,((I,J,P),(R,S,W))in enumerate(zip_longest(group_rows(1),group_rows(1,True))):
        assert (I,J)==(R,S)
        assert len(P)==sum(1 for x in W if not x[-1])
        for row,q in zip(P,(x for x in W if not x[-1])):
            assert row==q[:6]
        analytical+=len(W)
        C=Counter()
        for c,n,x,d,h,q in P:
            assert degree(I,J,x)in(-1,-2)
            p=tuple(k for k,v in enumerate(d)if v<0)
            name=owners(I,p,J,c)
            C[name,p,c]+=1;T[name][c]+=1
        U.extend([i,I,J,p,c,name,n]for (name,p,c),n in sorted(C.items()))
    assert len(U)==len({(i,p,c)for i,I,J,p,c,name,n in U})
    assert sum(sum(v.values())for v in T.values())==1841364
    assert analytical==2990763
    return dict(power=1,exact_inverse=jacob(),owners=T,rows=U,
                file_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in [path(1),path(1,True)]})
if __name__=='__main__':
    d=check()
    print(d['exact_inverse'],{k:sum(t.values())for k,t in d['owners'].items()})
    (results/'v20rfour_coverage.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
