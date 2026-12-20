"""Initial dlog system for the common FAA cut 1, detector 12.
Lebesgue measure dX dY dh dc da on [0,infty)^2 x [0,infty) x [0,1] x [0,infty).
Multiply the answer of the rational system by reg(gamma_key()).
"""
from v20jpent_linear import X,Y,a,d,h,c,l
from v20jric_p import rows,gamma_key as g0
from v20rvjet_rat import R,b,Q,reg,gamma,combine
import sympy as s

S=1+X+Y
H=1+h
C=1+a+h*c
U=H*X+Y
D=C*U+H
L=C*Y+H
Z=1+(1+a)*(X+Y)
A=1+a
B=1+X
def gamma_key():return combine(g0(),gamma(((1,1),(1,1)),((1,2),))[1])
def system():
    I=s.eye(2);M=s.Matrix([[0,0],[-1,1]]);N=s.Matrix([[0,0],[1,-2]])
    return [(X,I),(Y,4*I),(S,-8*I+M),(A,-I+M),(a,-M-N),(1-c,I),(D,2*I),(L,-3*I),(Z,N)]
def seed():
    # Tangential initial vector at X=Y=h=c=0 then a->0.
    g=reg(gamma(((1,2),(1,-1)),((1,1),))[1])
    return [s.Matrix([int(i==0),u/2])for i,u in enumerate(g)]
def weights():
    T=[]
    for (i,k,w,e,u,m,y),v in rows(0).items():
        assert u>=0
        for hslot in (0,1):
            f=((X,i),(Y,k),(S,w-1),(a,e-hslot),(U,u),(D,m),(L,y),(B,-1),(1-c,-1),(Z,hslot))
            T.append((tuple((q,n)for q,n in f if n),hslot,v*2/b))
    return T
if __name__=='__main__':
    print('det0',len(weights()),len(system()),gamma_key(),seed()[0])
