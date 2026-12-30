"""Cross-check the Mellin and direct Euler constructions on the same monomial."""
from v20rv_tkernel import *
from v20rv import kernel,masters,num
import v20rv_mellin as mm
from collections import defaultdict
def compare(b,p,third,N):
    c='tmp'
    X=[j for j,v in enumerate(p) if v[1]==-1]
    g=(2-sum(v[0]for v in p),-1+len(X))
    F,V,R=kernel(b,N)
    q=defaultdict(lambda:C(0))
    for M,w in masters(b,{(*p,g,third):{c:C(1)}}).items():
        fac,S,t=F(*M)
        v=w[c]*fac*S.v[0,0]*half**t
        k=0 if not third else 1 if M[4]==0 else 2
        q[k]+=v
    orig=mm.functions
    def fun(T,b,sector):
        yield c,third,tuple(v[0]for v in p),X[0] if X else 0,len(X),0,C(1)
    mm.functions=fun
    try:
        for item in grouped([],b):
            w,Z,power,G,cols,*_=solve(b,item,N)
            result=w*(G*Z.v)[0,0]*half**power
            ref=q[item[0][0]]
            print(p,third,item[0],result.str(16),ref.str(16),(result/ref-1).str(8),flush=True)
    finally:
        mm.functions=orig
if __name__=='__main__':
    ctx.prec=260
    for p in [[(0,0)]*3,[(0,-1),(0,0),(0,0)],[(0,0),(0,-1),(0,0)],[(1,0),(-1,0),(0,-1)]]:
        for third in (False,True):compare(C('.18'),p,third,92)

