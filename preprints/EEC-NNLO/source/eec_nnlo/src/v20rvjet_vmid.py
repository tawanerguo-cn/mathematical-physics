"""At t=1/2 the fourth u pole goes to infinity, so V3 must vanish."""
from v20jric_lastbnd import *
from v20jpent_seed import passage,split,vecaddsym,column
from math import factorial
def mid(j=1,n=6):
    _,T=vboundary(j)
    _,_,U,H=vlift(j)
    d=U[0].rows
    B,C,D=map(mat,H)
    initial=[column(4*d)for i in range(n+1)]
    for i,w in enumerate(T[:n+1]):
        for c,x in split(w).items():
            for k in range(n+1-i):
                vecaddsym(initial[i+k],c*(-s.log(2))**k/factorial(k),x)
                x=B*x
    out,_=passage({0:D,1:B,-1:C},initial,True)
    for k,v in enumerate(out):
        a=[(c,h,x[0])for c,y in v.items()for h,x in enumerate(y.tolist()[3*d:])if x[0]]
        t=[(c,h,x[0])for c,y in v.items()for h,x in enumerate((D*y).tolist())if x[0]]
        print('mid',k,'V3',a[:8],'R2',t[:8],flush=True)
if __name__=='__main__':mid()

