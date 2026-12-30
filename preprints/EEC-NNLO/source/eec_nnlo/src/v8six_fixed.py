"""Separate Schwinger integral with the positive parameters integrated exactly."""
import numpy as np
from scipy.special import hyp2f1
from v8six import *

def fixed(ij,x,y,z,h,N):
    _,n,v,_=graph(ij)
    R=z*x*y;m=1-x-y+R;A=x-R;B=y-R;U=1-y;V=1-x
    Z=m*R/(A*B);W=1-Z;e=1-h
    nodes,w=np.polynomial.legendre.leggauss(N)
    u=(1+nodes)/(1-nodes); wt=2*w/(1-nodes)**2
    ans=0
    for ax,T in decomp(ij).items():
        r=u[:,None] if 2 in ax else 0
        s=u[None,:] if 3 in ax else 0
        d=(wt[:,None] if 2 in ax else 1)*(wt[None,:]if 3 in ax else 1)
        C=1+r*U/A+s*V/B
        D=1+r+s+Z*r*s
        Dp=1+r+W*s;Dq=1+s+W*r
        L=Z*D/(Dp*Dq)
        if 0 in ax and 1 in ax:
            ang=D**(1+e)/(Dp*Dq*e**2)*hyp2f1(1,1,h,1-L)
        elif 0 in ax:ang=-D**e/(e*Dp)
        elif 1 in ax:ang=-D**e/(e*Dq)
        else:ang=D**(-h)
        for (a,b,c,k,l,i,j,t),num,den in T:
            f=np.polyval(num[::-1],e)/np.polyval(den[::-1],e)
            g=(Dp/D)**i*(Dq/D)**j*(Z/D)**t
            if (0 in ax and j)or(1 in ax and i):g*=(-e+L)/h
            ans+=f*A**a*B**b*R**c*m**k*np.sum(d*ang*g*C**(2-h-l))
    return ans/(U**n*V**v)

if __name__=='__main__':
    ref=json.load(open(ROOT/'results/v7ward.json'))
    val=[]
    for N in [12,24,48]:
        for ij in old.residual()[:6]:
            name='%s_%s'%ij
            s=fixed(ij,*ref['params'],N)
            v=ref['old_trace'][-1][name]
            val.append(dict(pair=ij,N=N,value=s,trace=v,relative=abs(s/v-1)))
        print(N,max(t['relative']for t in val[-6:]))
    (ROOT/'results/v8six_fixed.json').write_text(json.dumps(dict(params=ref['params'],rows=val),indent=2)+'\n')
