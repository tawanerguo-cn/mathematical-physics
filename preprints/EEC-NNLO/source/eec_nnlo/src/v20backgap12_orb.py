"""Conformal finite-part quadrature in the active toric coordinates."""
from v20backgap12_accel import *
import v20backgap12_accel as accel
import v20backgap12_quad as base
from math import factorial
@cache
def integ(e,l,n):
    # [z^l] int_0^1 t^(e+z-1) [2t/(1+t)]^j dt, j=0...n-1.
    with mp.workdps(100):
        r=[mp.mpf(0)if e==0 else (-1)**l/mp.mpf(e)**(l+1)]
        u=[mp.mpf(0)]+[mp.altzeta(i+1)*(-1)**i for i in range(l+1)]
        # u is the Laurent series for B_1(1+z).
        for j in range(min(e,0),max(0,e)):
            m=1+j if e>=0 else e-j
            for i in range(-1,l+1):
                a=int(i==-1)if m==0 else (mp.mpf(0)if i==-1 else (-1)**i/mp.mpf(m)**(i+1))
                u[i+1]=a-u[i+1]
        u=[x*2 for x in u]
        for j in range(1,n):
            r.append(u[l+1])
            for i in range(l+1,-1,-1):
                u[i]=2*((e+j)*u[i]+(u[i-1]if i else 0)-(1 if i==1 else 0))/j
        return np.array([ft(str(mp.fsum(v*q for v,q in zip(cheb(i),r))))for i in range(n)])
@cache
def shifted(n):
    a,w=nodes(n)
    return a/(2-a),w
@cache
def shifted_weights(n,e,l):
    return integ(e,l,n)@shifted(n)[1]
def setup():
    accel.nodes=shifted
    accel.weights=shifted_weights
    accel.power.cache_clear()

    base.nodes=shifted;base.weights=shifted_weights
    for e in range(-4,8):
        for j in range(3):
            a=shifted_weights(12,e,j)
            x=shifted(12)[0]
            exact=0 if e==0 else (-1)**j/ft(e)**(j+1)
            cond=max(1,sum(abs(a)))
            assert abs(a.sum()-exact)<1e-13*cond,(e,j,a.sum(),exact)
            q=integ(e,j,4)
            assert abs(a@(2*x/(1+x))-(q[0]+q[1])/2)<1e-13*cond
if __name__=='__main__':
    install(870);setup()
    produce(int(sys.argv[1]),int(sys.argv[2]),[int(x)for x in sys.argv[3].split(',')],sys.argv[4:],prefix='rad')
