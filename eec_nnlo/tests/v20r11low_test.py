"""Regression checks for independent detector charts and complete low-rank coverage."""
from collections import defaultdict
from functools import lru_cache
from math import prod
from v20r11low import *
from v20r11low_join import eq,dec,addto
def test_sources():
    from v20rvjet_scalar import get
    from v20rmv_scalar import Ds
    lp={(c,N,k):sum((Ds(i)*a for i,a in enumerate(w.coeffs())),Poly())
        for c,N,k,w in get() if N in chains}
    ref={(c,N,k):w for N in chains for c,r,k,w in rows(N) if not r}
    # The NLP raw input omits single-scale transverse monomials with just p.
    # In the 01 frame their unobserved distance integrates to a scaleless power.
    missing=lp.keys()-ref.keys()
    assert len(missing)==135
    for c,N,key in missing:
        m,k,W,Z,A,nu,eta=key
        assert 3 in N and k==0 and m==(A-2,0,0)
    assert all(lp[k]==v for k,v in ref.items())
    a=tab('input')
    assert sum(v for n,c,r,v in a['scalar']if not r)==len(ref)==11348
    assert sum(v for n,c,r,v in a['scalar']if r)==48988
    assert sum(v for n,c,r,v in a['raw']if not r)==334
    assert sum(v for n,c,r,v in a['raw']if r)==452
    print('LP',len(ref),'scaleless',len(missing),'r1',48988,flush=True)

def test_transform():
    # Evaluate in the 01 chart with a generic transverse point. Factor out D_det^-3b.
    x,y,r=X=(Q(2,9),Q(3,9),Q(4,9));B=Q(1,19)
    P=(x*y,x*r,y*r);d=(Q(1),Q(37,25),Q(22,25))
    U=tuple(a*z for a,z in zip(P,d));F=sum(U)
    @lru_cache(None)
    def mon(m,W,Z):
        return prod(z**p for z,p in zip(U,m))*prod(z**p/(1-z)**q for z,p,q in zip(X,W,Z))
    for det,(i,j) in enumerate(((0,1),(0,2),(1,2))):
        for N in chains:
            a=defaultdict(Q);c0=defaultdict(Q)
            u=(2+3*B)*sum((F-U[2-h])/X[h]for h in (i,j))-(6+8*B)*F
            for c,r0,(m,k,W,Z,A,nu,eta),q in rows(N):
                a[c,k,A,nu,eta]+=q(B)*mon(m,W,Z)*(1 if r0 else u)/d[det]
            for c,D in projected(N,det):
                for (m,k,W,Z,A,nu,eta),q in D.items():
                    assert sum(m)-k-A==-2
                    c0[c,k,A,nu,eta]+=q(B)*mon(m,W,Z)
            assert all(a[t]==c0[t]for t in a.keys()|c0.keys()),(N,det)
    print('detector checks',len(chains)*3,flush=True)
def test_totals():
    a=tab('sum')
    b=defaultdict(dict)
    slots={(c,n)for n,c,r,w in tab('input')['scalar']}
    for c,N,row in a['by_N']:
        slots.remove((c,name(N)))
        addto(b[c],dec(row))
    assert not slots
    assert set(b)=={'FFA','FFF','FAA','FAf','FFf','Fff','S'}
    from v20r11low_eik import key0
    assert len({key0((0,3),0,c,False).casefold()for c in b})==len(b)
    check=defaultdict(dict)
    for c,k0,p,k,v in a['terms']:
        assert k0==p==0 and k<=0 and k not in check[c]
        check[c][k]=dec({k:v})[k]
        assert not check[c][k].free_symbols
    for c in b:assert eq(b[c],check[c])
    print('terms',len(a['terms']),'groups',len(a['by_N']),flush=True)
if __name__=='__main__':
    test_sources()
    test_transform()
    if '--source-only'not in sys.argv:test_totals()
