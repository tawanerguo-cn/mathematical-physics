"""Rebuild support, replay positive flags and compare both angular components."""
from v20rfguard import guard
if __name__=='__main__':guard(820)
import json
from math import comb
from collections import Counter
from itertools import product
from flint import fmpq as Q
from v20rfbeam_core import angular
from v20w13 import survey,specs,kernels,results,emit,verify

def angles(d,e,k,x,y,r):
    V=[Q(0)]*4
    for (i,ex),f in angular(d,e,k):
        g=f[0]
        for p,l in zip((x,y,r,y+r,x+r,x+y),ex):g*=p**l
        V[i]+=g
    return V

def infinity(f,n,x,y,r):
    """t=1/|p| at angular infinity in two dimensions, averaged term by term."""
    q=x+y
    order=2*(f-n)
    if order<0:return Q(0)
    coeff=Q(0)
    for i in range(min(order,f)+1):
        for j in range(min(i,order-i)+1):
            for k in range(order-i-j+1):
                l=order-i-j-k
                if l>k:continue
                # Choose j,l quadratic terms in the two factors.
                power=i+k-j-l
                assert power%2==0
                coeff+=comb(f,i)*comb(i,j)*(-2)**(i-j)*(-1)**k*comb(n+k-1,k)*comb(k,l)*(
                    -2*y/q)**(k-l)*(y*(x+r)/(r*q))**l*Q(comb(power,power//2),2**power)
    return -coeff/(2*(r*q)**n)

def angular_check():
    total=0
    for x,y,r in [(Q(2,9),Q(3,9),Q(4,9)),(Q(5,11),Q(4,11),Q(2,11))]:
        for n,f in product(range(1,5),range(7)):
            a=y*(x+r)
            term=(sum((comb(f,k)*(-x)**(f-k)*(x+r)**(k-n)
                       for k in range(n,f+1)),Q(0))/(y**n*r**f))
            G1=1/a**n-Q(2,3)*term
            G0=infinity(f,n,x,y,r)+Q(2,3)*term
            assert angles(-1,f,n,x,y,r)==[G0,G1,0,0],(n,f)
            assert angles(f,-1,n,y,x,r)==[G0,0,G1,0],(n,f)
            total+=2
        for nu,f in product(range(4),range(5)):
            c=(y*(x+r))**nu
            assert angles(-1,f,-nu,x,y,r)==[c/6,c/3,0,0]
            h=f**2
            assert angles(-2,f,0,x,y,r)==[Q(h,6),Q(h,3),0,0]
            total+=2
    return total

def replay():
    T,n,_=survey()
    A=json.loads((results/'v20w13.json').read_text(encoding='utf8'))
    assert dict(n)==A['rows'] and sum(n.values())==199521
    assert json.loads(json.dumps([(*k,v)for k,v in sorted(T.items())]))==A['keys']
    need={m for t in T for m in specs(t)}
    assert len(need)==len(A['paths'])==59
    counts=Counter()
    for (kind,m,g),path in A['paths']:
        key=kind,m,tuple(g)
        need.remove(key)
        chart,K,first=next((c,K,f)for c,K,f in kernels(key)
                           if json.loads(json.dumps(c))==path['chart'])
        axes=tuple(path['axes'])
        assert sorted(axes)==list(range(5 if kind=='chain'else 4))
        assert first is None or axes.index(first)<axes.index(1-first)
        Q0=verify(K,axes)
        assert Q0==path['layers']
        letters={v for q in Q0 for group in q['letters']for v in group}
        assert letters<={'-1','1'}
        counts[kind]+=1
    assert not need
    return dict(sources=n,groups=len(T),paths=counts,chainCandidates=sum(
        v for k,v in T.items() if k[3]=='chain'))

if __name__=='__main__':
    report=dict(angles=angular_check(),**replay())
    print(report)
    emit(results/'v20w13_check.json',report)
