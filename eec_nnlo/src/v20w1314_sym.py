"""Split off the t=0 endpoint and fold at t -> 1/t, over Q."""
from v20w1314 import *
from flint import fmpq_poly as QP
from math import prod
def polyact(f,X):
    Y=0*X
    for z in reversed(f):Y=mv(M[0],Y)+int(z)*X
    return Y
def regular(C):
    x=QP([0,1])
    f=prod((x-j)**7 for j in EV if j)
    d,u,v=f.xgcd(x**6)
    assert d==1
    q=(x**5*v).coeffs()
    D=math.lcm(*(int(y.q) for y in q))
    Q=polyact([int(y*D)for y in q],C)
    N=C*D-mv(M[0],Q)
    a=N
    for _ in range(6):a=mv(M[0],a)
    assert not a.any() and not polyact(f.coeffs(),Q).any()
    # These two identities on the required columns suffice, regardless
    # of any other generalized eigenspaces of the large connection.
    return Q,N,D
def fold():
    labels,den,(U,T,B)=columns()
    C=-(mv(M[0],U)+mv(M[1],T)+mv(M[2],B))
    Q,N,D=regular(C)
    A=D*U+Q
    J=A-mv(P,A)
    X=2*D*T-A; Z=2*D*B-A
    out=np.stack([J,X+mv(P,X),Z+mv(P,Z),N,A,D*T,D*B])
    den=[d*D for d in den]
    for j in range(len(labels)):
        q=math.gcd(den[j],*out[:,:,j].flat)
        out[:,:,j]//=q
        den[j]//=q
    return labels,den,out

