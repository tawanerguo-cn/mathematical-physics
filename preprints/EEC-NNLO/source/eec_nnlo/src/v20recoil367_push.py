"""Test active residues of the four corner kernels with x=-s^2/(1-s^2)."""
from v20rvjet_push import *
from flint import fmpq_mat
import sys
r,y,t,z=X,Y,a,d
Z=1-z*z
L=1
x=-z*z
Q0=1+t
a0=Z+t
f=Z+y*t
e=Z*Q0-x*y*t
g=Z*Q0+x*y*t*r
D=Z*a0+x*f*r
K=Z*a0*Q0+x*f*r*t
ks=[a0,e,K,f*g]
def model(mode=2,extra=True):
    m=ks[mode]
    v=[(r,1),(1+r,-2),(y,3 if mode%2 else 1),(m,-2),(Z,2 if mode<2 else 4)]
    if extra:v+=[(D,0),(Q0,0)]
    return [(p,s.Matrix([[q]]))for p,q in v]
def trial(i=2,extra=True):
    v=model(i,extra)
    R=Push(v,'X',[(P[factor(D)[1][0][0]],None)]if extra else None)
    X0=Push(R.next,'Y',endpoint=1)
    print('t system',[(str(P[k]),int(degrees[k][2]),A.rank())for k,A in X0.next.items()])
    T=Push(X0.next,'a',[(Q0,None)]if extra else [],endpoint=0)
    return R,X0,T
if __name__=='__main__':
    for q in sys.argv[1:]:trial(int(q))
