"""Mixed ray A=1-X ~ t with loop F ~ A^2. Integrate beta before y and r."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_mix import *
from v20rvjet_rat import gamma,combine,R,b,norm,put,reg
from v20backm4_soft import encode
from math import comb
import sympy as S
@cache
def reduce2(M,v,dmax,nu):
    if v[0]:return reduce2(M[::-1],v[::-1],dmax,nu[::-1])
    n=len(v)-int(bool(v[-1]))
    lev=len(v)-2
    m=nu[-1]+1 if v[-1]else 0
    L=lev-m
    assert (M[0]^M[n-1])==9
    N=[(lev-dmax,-1),(L,-1)];D=[(lev,-1)]
    if m:N.append((m,0))
    factors=[(nu[i]+1-L*int(i in (0,n-1)),int(i in (0,n-1)))for i in range(n)]
    if m:
        I=[x for i,x in enumerate(factors)if (M[i]^M[-1])in(14,15)]
        assert I and len(I)<n
        p,q=map(sum,zip(*I))
        N.append((p-m,q));D.append((p,q))
    N+=factors
    D.append((sum(j for j,t in factors)-m,2))
    return (*gamma(tuple(N),tuple(D)),L)

def loop2():
    T={}
    for i,q,c,f,M,v,dmax,Y in moments():
        if f!=2:continue
        for nu,j,r,y,d,z,t in Y:
            R0,G,L=reduce2(tuple(M),tuple(v),dmax,tuple(nu))
            put(T,(c,G,r-L,y-L,d+L,z),R0*b**j*Q(t))
    return {k:v for k,v in T.items()if v}


def run():
    T=loop2()
    assert not T
    hist=Counter()
    for i,q,c,f,M,v,dmax,Y in moments():
        if f==2:hist[c,len(M)]+=1
    print(hist)
    out=dict(regions=sum(hist.values()),by_color_and_size=sorted([*k,v]for k,v in hist.items()),surviving=len(T))
    (results/'v20backr1s_mix2.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
