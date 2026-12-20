"""Check generalized odd moment IBP and the 4th-root endpoint quotient."""
from v20rfseven_guard import install
if __name__=='__main__':install(950)
from v20backvv_rank import *
from v20backvv_odd import P,x,primitive,partial,odd,boundary
from flint import acb,arb,ctx
import v20vv as vv
import json
def periods():
    paths={}
    W={w for n in range(5) for w in wds(n)}
    R=(acb(0),acb(1),acb(0,1),acb(-1),acb(0,-1))
    A=vv._gpl(W,R,arb(1)/2,240,True)
    B=vv._gpl(W,tuple([0,1]+[1-z for z in R[2:]]),arb(1)/2,240,True)
    for w in W:
        z=acb(0)
        for i in range(len(w)+1):
            u=tuple(1-j if j in (0,1)else j for j in reversed(w[:i]))
            z+=(-1)**i*A[w[i:]]*B[u]
        paths[w]=z
    return paths
def tests():
    paths=periods()
    def ev(row):
        return sum((paths[w]*q for w,q in row.items()),acb(0))
    rank=[];maxdist=arb(0)
    for n in range(1,5):
        y=quotient(n)
        for w,v in y.items():
            error=abs(paths[w]-ev(v))
            assert error.contains(0),(w,v,error)
            maxdist=max(maxdist,error.upper())
        rank.append(5**n-len(y))
    print('ranks',rank,maxdist,flush=True)
    checks=0
    for b in (0,1,-1):
        for r in [*range(-8,0),0,1,3,5]:
            num=(x*x-b)**max(r,0);den=(x*x-b)**max(-r,0)
            deriv=num*((1+2*r)*x*x-b)
            for w in wds(3,(0,1,-1)):
                a=w[0]
                h=odd(deriv,(x*x-b)*den,w)
                plus(h,odd(2*x*x*num,(x*x-a)*den,w[1:]))
                plus(h,boundary(b,r,w),-1)
                assert not h,(b,r,w,h)
                checks+=1
    print('IBP',checks,flush=True)
    def period(key):
        r=ev(lift(key,0))
        return r/acb(0,1)if key[:2]==('J',-1)else r
    j1=period(('J',1,()))
    j2=period(('J',-1,()))
    assert (j1+arb(2).log()).contains(0)
    assert (j2-arb.pi()/4).contains(0)
    for m in range(-2,8):
        for t in range(4):
            v=primitive(0,m,(0,)*t)
            val=sum((period(k)*c for k,c in v.items()),acb(0))
            assert (val-Q((-2)**t,(2*m+1)**(t+1))).contains(0)
    data=dict(words=len(paths),free_ranks=rank,largest_distance=maxdist.str(10),primitive_checks=checks)
    (vv.ROOT/'results/v20backvv_odd_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    with ctx.workdps(64):tests()
