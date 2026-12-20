"""Remaining FAA cut 1, detectors 12 and 01. Exact six-parameter rational input.
For j=0 or 2, compact(j) returns {(X,Y,S,1+Y,a,U,D,L) integer powers: rational R(b)}.
rows(j) expands 1+Y and returns {(X,Y,S,a,U,D,L) integer powers: R(b)}.
Dictionaries contain all rational prefactors including the detector weight.
Multiply by reg(gamma_key()) and the common integration form below.

Positive axes X,Y,a,d,h, with 0<c<1. Set
  S=1+X+Y, H=1+h, C=1+a+h*c, U=H*X+Y, D=C*U+H, L=C*Y+H.
Write delta=[j=0], sigma=1 if j=0 else -2. Common form
  X^((4-3*delta)b) Y^(4b) S^(-8b) d^(b-1) (1+d+a)^(1-2b) (1-c)^(sigma*b-1)
  * U^(-3*(1-delta)b) D^(2b) L^(-3*delta*b) / ((1+X)*(d*S+a)).
No extra 16. With log measures rather than ordinary Lebesgue, increase all six integer powers by 1.
"""
from v20jpent_last import last
from v20rvjet_rat import b,R,Q,combine,reg,norm,gamma,poch
from v20input import results
from functools import lru_cache
from collections import defaultdict
from math import prod,comb
import json

def gamma_key():
    return combine(norm()[1],gamma(((1,1),(1,-2)))[1])

@lru_cache(None)
def part(j,p,m):
    assert j in (0,2) and 0<=p+m<=3
    delta=int(j==0)
    J=3-p-m
    for_k=[]
    for k in range(J+1):
        a=3-m-k
        R0=(-1)**(J-k)*comb(J,k)*poch(2,-1)/poch(2-k,-1)
        for n in range((a if delta else m)+1):
            R1=prod(((a-3*(1-delta)*b-l)*(3*delta*b-m+l)/(l+1)for l in range(n)),start=R(1))
            T=R0*R1*poch(3-k-n,-2)
            if T:for_k.append(((n,J-k,a-n,k+n-3,m-n),T))
    return for_k

@lru_cache(None)
def compact(j):
    delta=int(j==0);sigma=1 if j==0 else -2
    factor=-norm()[0]*sigma*b/(4*b-2)
    out=defaultdict(R)
    for pw,nu,eta,A,tag,val in last(1,j):
        p,q,m,i,z,w,v,W,d,g=map(int,pw)
        assert tag=='p'and (q,W,d,g)==(0,-1,0,1)
        assert tuple(nu)==(1,0,0)and A==2 and not eta
        for (n,l,U,D,L),coef in part(j,p,m):
            out[i-delta,z+n,-i-z-w-v,v,l,U,D,L]+=factor*val*coef
    return {k:v for k,v in out.items()if v}

@lru_cache(None)
def rows(j):
    out=defaultdict(R)
    for (i,z,w,v,l,U,D,L),val in compact(j).items():
        assert v>=0
        for h in range(v+1):out[i,z+h,w,l,U,D,L]+=val*comb(v,h)
    return {k:v for k,v in out.items()if v}

def run():
    data=dict(scope=__doc__,gamma_key=gamma_key(),terms={})
    for j in (0,2):
        D=rows(j)
        print(j,len(compact(j)),len(D),[(min(v),max(v))for v in zip(*D)],min(w.val()for w in D.values()),flush=True)
        data['terms'][j]=[[k,list(map(str,v.u.coeffs())),list(map(str,v.v.coeffs()))]for k,v in D.items()]
    (results/'v20jric_p_rows.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
