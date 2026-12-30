"""Symmetrize and collect the five-propagator cuts as rational energy functions."""
from v20rfdbl import *
from flint import fmpq_mpoly_ctx as Ring
from math import prod
ring=Ring.get(('x','y','r','s','b'))
x,y,r,s,b=ring.gens();T=x+y+r+s
forms=(x,y,r,s,x+y+r,x+y+s,T,b)

def collect(N,combine=True):
    eq=defaultdict(lambda:defaultdict(Q))
    for parent,I,J,c,j,X,D,a in rows(N,'top'):
        assert D in ((0,-1,-1,0,0),(0,0,-1,-1,0))
        same=D[3]<0
        u,v,r0,s0=X
        u1,v1=(u,v)if same else(v,u)
        for w,z in [(X,J),((u1,v1,s0,r0),tuple(18-q for q in J))]:
            key=(I.count(15),same,c)if combine else(parent,I.count(15),same,c)
            eq[key][*w,-z.count(7),-z.count(11),degree(I,z,w),j]+=a/2
    return {k:{m:v for m,v in V.items()if v}for k,V in eq.items()}

def term(m):
    return prod((p**n for p,n in zip(forms,m)if n),start=ring.constant(1))

def expression(V):
    if not V:return ring.constant(0),ring.constant(1)
    mn=tuple(min(min(z),0)for z in zip(*V))
    A=sum((c*term(tuple(i-j for i,j in zip(m,mn)))for m,c in V.items()),ring.constant(0))
    B=term(tuple(-v for v in mn))
    gcd=A.gcd(B)
    return A//gcd,B//gcd

def show(N,combine=True):
    for key,V in sorted(collect(N,combine).items()):
        A,B=expression(V)
        print(key,len(V),A.factor(),B.factor(),flush=True)

if __name__=='__main__':
    import sys
    show(int(sys.argv[1])if len(sys.argv)>1 else 1,'separate'not in sys.argv)

