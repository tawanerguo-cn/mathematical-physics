"""Direct angular integration at integer powers checks the two projections."""
import numpy as np
from math import pi,factorial as fac,comb
from v20puretri import ROOT,values
from v20puretri_kernel import verify
import json


def sphere():
    t,w=np.polynomial.legendre.leggauss(16)
    t=(1+t[:,None])/2
    phi=np.arange(32)*2*pi/32
    biggest=0
    for x,y,z in ((.2,.3,.5),(.52,.41,.07),(.31,.1,.59)):
        L=x+y
        M=x+z
        R=y*z/(L*M)
        a=L*t
        b=M*(R*t+(1-R)*(1-t)+2*np.sqrt(R*(1-R)*t*(1-t))*np.cos(phi))
        N=x*(1+x*x)+a*(x*L+M**3)+b*(x*M+L**3)-y*z*(a*a+b*b)
        for n in range(1,5):
            exact=0
            for j,k,v in [(0,0,x*(1+x*x)),(1,0,x*L+M**3),(0,1,x*M+L**3),
                          (2,0,-y*z),(0,2,-y*z)]:
                j+=n-1
                k+=n-1
                exact+=v*L**j*M**k*fac(j)*fac(k)/fac(1+j+k)*sum(
                    comb(j,m)*comb(k,m)*R**m for m in range(min(j,k)+1))
            avg=np.sum(w[:,None]*N*(a*b)**(n-1))/64
            biggest=max(biggest,float(abs(avg/exact-1)))
    assert biggest<1e-12
    return biggest


def test():
    assert verify()
    assert json.loads((ROOT/'results/v20puretri.json').read_text(encoding='utf8'))['values']==list(map(str,values()))
    print('12 direct sphere moments, max relative error',sphere())


if __name__=='__main__':
    test()
