"""Projection of the highest parallel scalar on the energy moments of degree at most one."""
import sympy as sy
from functools import lru_cache
b=sy.Symbol('b')
t=sy.symbols('F X Y')
@lru_cache(None)
def F(i,j):
    if i+j==0:return t[0]
    if i+j==1:return t[1+j]
    m=i+j-2
    w=triple(i-2 if i>=2 else 0,j if i>=2 else m)
    return w[0 if i>=2 else 2-i]

def system(i,j):
    A=2+3*b+i;B=2+3*b+j;C=2+4*b+j;L=5+8*b+i+j
    return A,B,C,L

def g(i,j):
    A,B,C,L=system(i,j)
    return (C*(F(i,j)-F(i+1,j))+(2*L-C-2)*F(i,j+1))/(2*L)

@lru_cache(None)
def triple(i,j):
    A,B,C,L=system(i,j)
    R=sy.Matrix([[C,-(2*L-C-2*b),0],[0,-(C+1),2*L-C-1-2*b],[0,-B-L-1,A]])
    w=sy.Matrix([C*F(i+1,j)-2*A*g(i,j),2*B*g(i,j)-(C+1-2*b)*F(i,j+1),-A*F(i,j+1)])
    return [sy.factor(q)for q in R.inv()*w]

if __name__=='__main__':
    print(triple(0,0))
    for pair in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]:
        i,j=pair
        a=triple(i+1,j);c=triple(i,j+1)
        print(pair,*(sy.factor(q-w)for q,w in zip(a[1:],c)))

