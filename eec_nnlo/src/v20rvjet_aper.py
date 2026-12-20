"""Boundary and Euler words for the last 0,1,2 system."""
from v20rvjet_astage import *
from v20kq import periods as alternating
from v20rvjet_period import inverse,sym
import sympy as s
def boundary(j):
    E=BoxEuler(j)
    W=initial_u(j)
    F=[kron(w,s.Matrix([1,1,1,0]))for w in W]
    print('u',j,time.time(),flush=True)
    V=moments(E.Z[0],E.Z[1],F)
    print('z',j,time.time(),flush=True)
    Y=[w.col_join(s.zeros(w.rows,1))for w in V]
    A=E.T[0]
    return E,Y
if __name__=='__main__':
    for j in range(3):
        E,Y=boundary(j)
        print('init',j,Y[0].rows,flush=True)

