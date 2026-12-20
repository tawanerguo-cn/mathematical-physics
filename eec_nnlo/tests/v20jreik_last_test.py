"""Independent angular sums by expanding H_sigma before the sphere average."""
from v20jreik_last import *
from v20jpent_check import regular_axis,evalr
import numpy as np
from scipy.special import gamma as g, rgamma, hyp2f1, beta

def line(j,a,k,z,B,N):
    sigma=1 if j==0 else -2
    S=sigma*B
    P=( -3*B if j==0 else 0 )+k
    A=S+a
    ff=hyp2f1(-A,-P,B,1-z)
    previous=hyp2f1(1-A,-P,B,1-z)
    ans=0
    m=2-a-k
    for l in range(m):
        if l+a+k>0:
            ans+=beta(B+A,B+P)*ff*S/(l+S)
        nxt=((2*A+B-(A-P)*(1-z))*ff-A*z*previous)/(B+A)
        previous,ff=ff,nxt
        A+=1
    h=beta(B+A,B+P)
    for l in range(m,N):
        ans+=h*ff*S/(l+S)
        h*=(B+A)/(2*B+A+P)
        nxt=((2*A+B-(A-P)*(1-z))*ff-A*z*previous)/(B+A)
        previous,ff=ff,nxt
        A+=1
    return ans

def coupled(j,a,k,z,B):
    X=[.6*(1-z),.6*z,.4,.4+.6*z,1-.6*z,.6]
    if j==0:
        C0=2*g(1+B)**3*g(1-B)/g(1+2*B)
        R0=3*g(1+B)**2*g(1-2*B)*g(1+2*B)/(g(1+3*B)*g(1-B))
        L=angular_connection(0)
        V=regular_axis(z,B,[R0,C0,C0],np.array(L[1],float),(1,np.array(L[0],float)))/(2*B)
        M=moments0()
    else:
        V=[-2*B*g(B)**2*g(1-2*B)]
        M=moments2()
    return sum(prod(u**p for u,p in zip(X,pw))*evalr(w,B)*V[i] for (pw,i),w in M[a,k].items())

def test():
    errors=[]
    for B,z in ((1.63,.37),(2.21,.44)):
        for j in (0,2):
            for a,k in moments0():
                grid=[line(j,a,k,z,B,m)for m in (1000,2000,4000,8000)]
                for n in range(3):
                    c=2**(-B-n)
                    grid=[(v-c*u)/(1-c)for u,v in zip(grid,grid[1:])]
                ref,=grid
                y=coupled(j,a,k,z,B)
                err=abs(y-ref)/(1+abs(ref))
                print(B,j,a,k,y,ref,err,flush=True)
                errors.append(err)
    print('max',max(errors),flush=True)
    assert max(errors)<1e-8

if __name__=='__main__':test()
