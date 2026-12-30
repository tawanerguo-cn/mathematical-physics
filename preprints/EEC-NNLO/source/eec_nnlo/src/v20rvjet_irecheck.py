"""Independent bubble family with 1/(1-x) and f^-1 as a diagnostic of the i=1 angular system."""
import v20rvjet_mixed as mx
from v20rvjet_iweight import *
from v20rvjet_ifinal import grab

def select():
    return [(name,key,w) for name,key,w in mx.packed()if key[3]==(0,1,0)]
def direct():
    only=select();old=mx.packed
    try:
        mx.packed=lambda:only
        return finish(mixed(),False)
    finally:mx.packed=old
def checkweight(j):
    D={};n,Gn=norm()
    for name,key,v0 in select():
        (p,f,q),k,(y,x,r),Z,A,nu,eta=key
        assert Z==(0,1,0) and k==1
        g,G=alpha_rational(*key[:1],key[2],key[3],A,nu,eta,(0,3))
        p-=A
        pref=n*g*scalar(v0)
        y0=y+int(j!=1);x0=x+int(j!=2);r0=r+int(j!=0)
        power=(1+q+f+r0,1+p+x0+y0-1,0,r0,-2-r0-x0-y0+1)
        for (i,k,h0,h1,l),a in angular1(j,f,q,0).items():
            e=add(power,(0,0,i,0,0))+(0,k+x0,y0,h0,h1,-1)
            # The p^b loop factor is P^b. It is component 1 of the eikonal system.
            addterm(D,(e,l*6+1,combine(Gn,G)),cv(pref*a))
    return D
def solvecheck(j):
    tag='irecheckP'
    if not path(tag,j).exists():
        E=IEuler(j)
        Y=first(E,checkweight(j))
        A=grouped(1,E,Y)
        D=grouped(2,E,A)
        stash(tag,j,D)
        E.clear()
    return compute(tag,j,grab(j))
if __name__=='__main__':
    ref=direct()
    print('ref',ref,flush=True)
    alt=merge(*(solvecheck(j)for j in (1,0,2)))
    diff=merge(alt,{k:-v for k,v in ref.items()})
    print('difference',diff,flush=True)
    assert all(not v for v in diff.values())
