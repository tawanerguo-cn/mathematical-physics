"""Derivative in the Mellin exponent on the fully saturated face."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20input import results,colors,Q
from v20backrad import candidates,pieces,series
from collections import defaultdict
import json
def correction():
    out=[Q(0)]*7
    lp=[Q(0)]*7
    for i,R,F,w in candidates():
        src=defaultdict(list)
        for c,j,t,n,d in R:
            if j==0:src[t].append((c,Q(n,d)))
        for t,v,r in w:
            rem=sum(k<<l for l,k in enumerate(r))
            for d,n in pieces(F,v,rem,2).items():
                if max(d[:3])<0 and d[-1]==1:
                    assert d[3:6] in [(1,0,1),(1,0,0),(0,1,0),(0,0,1)]
                    # The scalar source is Sigma^(-3-2*b) here, differentiated
                    # in b at fixed input coefficients. Divide by two for delta.
                    for c,q in src[t]:out[c]+=q*n/6
            if rem==15:
                for d,n in pieces(F,v,0,3).items():
                    assert d==(-1,-1,-1,0,0,0,0)
                    for c,q in src[t]:lp[c]+=q*n
    return [str((x-y)*3/4)for x,y in zip(out,lp)]
if __name__=='__main__':
    a=correction()
    print(a)
    (results/'v20backrad_deriv.json').write_text(json.dumps(a)+'\n',encoding='utf8')

