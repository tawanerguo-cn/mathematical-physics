"""Independent specialisation of the translated Gauss moments at b=1.

Rational and zeta(2) entries are exact.  F_1 becomes a cubic-polynomial
series, F_2 the tail of 1/[(n+3)(n+4)].  No differential recurrence is
used in direct().
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
from v20rpair_tail import forward,evaluate
from functools import lru_cache
from v20input import results
import sympy as s,json
from math import comb
@lru_cache(None)
def tail(p,j,d):
    if not d:return 1/s.Integer(p+j)
    if d==2:return (1/s.Integer(p+3)+(1-p-j)*tail(p,j,1))
    assert d==1
    if j==3:return s.zeta(2)-s.harmonic(p+2,2)-1/s.Integer(p+3)
    if j==4:return 1/s.Integer(p+3)-s.zeta(2)+s.harmonic(p+3,2)
    L=(3,4,j)
    return -sum(s.harmonic(p+r-1)/s.prod(v-r for v in L if v!=r)for r in L)
@lru_cache(None)
def direct(p,k,C,d,e):
    h=0 if d==0 else d+3
    assert C>h
    def seq(n):
        if not d:return int(n==0)
        m=n+p
        return m*(m+1)*(m+2)*comb(n+d-1,d-1)
    # (1-t)^(C-1) times the series for leg 1 is a polynomial.
    r=[sum((-1)**(j-i)*comb(C-1,j-i)*seq(i) for i in range(j+1))for j in range(C)]
    return s.expand(sum(a*tail(p,k+j,e)for j,a in enumerate(r)))
def moments(p,k,C):
    return [direct(p,k,C,i&1,i>>1)for i in range(4)]
def verify():
    # (5,7,25), b=1 gives (alpha,beta,kappa,C)=((3,3),(0,5),0,8).
    alpha=(3,3);beta=(0,5);C=8
    T={(h,l):moments(3,h,C-l)for l in range(4)for h in range(l+1)}
    g=[s.Integer(3*4*5),1/s.Integer(6*7)]
    n=0;models={}
    for p in range(3,16):
        for d in range(4):
            for e in range(3):
                x=evaluate(p,alpha,beta,g,(d,e),T)
                assert not s.expand(x-direct(p,0,C,d,e)),(p,d,e,x,direct(p,0,C,d,e))
                n+=1
        if p in (3,15):models[p]=str(direct(p,0,C,1,1))
        if p==15:break
        nextT={}
        for (h,l),M in T.items():
            g1,J=forward(p,alpha,beta,h,C-l,g,M)
            assert all(not s.expand(x-y)for x,y in zip(J,moments(p+1,h,C-l)))
            nextT[h,l]=J
            n+=4
        T=nextT;g=g1
    obj=dict(checks=n,specialisation='b=1, kappa=0,C=8, alpha=(3,3), beta=(0,5)',sample=models)
    print(obj)
    (results/'v20rpair_tail_test.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':verify()
