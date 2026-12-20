"""Explicit coefficient bounds for the actual EEC cuts by interpolation in b.
For N>=0 these are bounds on the coefficient of z^N (log z)^l in zE.
No statement about the rational coordinates of a period basis is implied.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from flint import ctx,arb
ctx.threads=1
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from math import gcd
from v20input import getlines,results
from hashlib import sha256
import gzip,json
BETA=F(1,64)
SHIFT=F(1,32)
TARGETS=(400,2000)
BIG={'RR':2,'RV':3,'UV':1}
RAY={'RR':200,'RV':60,'UV':60}
A=160
def ball(v):
    v=F(v)
    return arb(v.numerator)/v.denominator
def up(v):
    return int(v.upper().ceil().unique_fmpz())
def up_log_bound(v):
    return up(v.log()/arb(2).log())
def score(O):
    t=Counter(i for sel in O for i in sel)
    return max(t[0],t[1],2*sum(sel==(0,1)for sel in O),max([0]+[2*j for k,j in t.items()if k>=2]))
def support(cut,P):
    d=P['dim'];m0=P['max_shift']
    n=4+(cut=='RR')
    col=n-3
    js=3+(cut!='UV')
    data=json.loads(gzip.decompress((results/('v20degrees_mellin_'+cut+'.json.gz')).read_bytes()))
    U=Counter();pol=Counter();opt=Counter();pos=Counter()
    from v20mfan import base,info
    import numpy as np
    for (E,m,V),(L,S),row in zip(getlines('M'+cut),data,getlines(cut),strict=True):
        assert E==row[0] and len(E)<=6
        _,rates,v=info(cut,np.array(V,dtype=np.int64),E,m,base(cut,E,m))
        assert rates.tolist()==S and v.tolist()==[r[col]for r in V]
        if cut=='RV':assert row[1]==m
        if cut!='RV':
            assert all(0<=q[1]<=4 for q in row[1])
        for r in range(2,n):
            opts=[list(combinations([i for i in range(n) if i!=r and e&(1<<i)],
                                    2-int(bool(e&(1<<r)))))for e in E]
            best=min(map(score,product(*opts)))
            assert best<=2*(BIG[cut]+1)
            opt[best]+=1
        D=len(V[0]);assert D<=d
        w=[v[col]for v in V]
        assert all(a>=1-m0 and (s or u or a>0)for u,a,s in zip(w,L,S))
        for a,s,u in zip(L,S,w):
            if u>0:
                assert a>=0 and u<=2 and s in (u,2*u,3*u)
                pos[(u,s)]+=1
        for m in (1,2,3):
            if not any(u>0 and s==m*u for u,s in zip(w,S)):continue
            slopes=[s-m*u for s,u in zip(S,w)if u>=0]
            assert max(map(abs,slopes))<=18
            U['sum_s']=max(U['sum_s'],sum(sorted([j for j in slopes if j>0],reverse=True)[:D]))
            U['sum_w']=max(U['sum_w'],sum(sorted(w,reverse=True)[:D]))
            # At denominators >4 only passive w=0 axes can resonate. Their
            # multiplicity is at most D-1 since a residue uses an active ray.
            for q in range(5,19):
                pol[q]=max(pol[q],min(D-1,sum(1 for j in slopes if j and j%q==0)))
    for q in range(1,5):pol[q]=d+2
    assert U['sum_w']<=P['max_weight']
    U['sum_w']=P['max_weight']
    return dict(optimal_twice_degree=dict(opt),positive_rays={str(k):v for k,v in pos.items()},
                pole_orders={k:v for k,v in sorted(pol.items()) if v},**U)

def blaschke(B,L,pol):
    # Group poles of given reduced denominator q by unit intervals on each side.
    z=BETA
    tot=arb(0);density=0
    for q,v in pol.items():
        phi=sum(gcd(j,q)==1 for j in range(1,q+1))
        density+=v*phi
        for j in range(1-q,q):
            if gcd(j,q)!=1:continue
            dist=abs(F(j,q))-z if j else z
            tot+=v*ball(1+2*(B+z)/dist).log()
    # For any integer m>=1 the interval [m,m+1) has phi(q) points.
    for m in range(1,max(int(L),int(B))+1):
        tot+=density*(int(m<=B)+int(m<=L))*ball(1+2*(B+z)/(m-z)).log()
    return density,up(tot/arb(2).log())

def budgets(cut,a,cert,ell,target):
    f=a['mellin']
    d,W,M=f['dim'],f['max_weight'],f['max_shift']
    q=(f['unit_radius_inverse']-1).bit_length()
    mass=(2*f['mass']-1).bit_length()
    S=cert['sum_s']
    L=F(ell)+SHIFT;B=F(BIG[cut])+SHIFT
    assert L>=32
    left_rate=q*W+4
    right_rate=RAY[cut]
    # Two extra powers N+2 in p and N+2-p in the binomial.
    order=4*ell+5
    C=1500+32*up_log_bound(ball(L+2))
    C+=up(ball((32+12*L)*mass))
    C+=up(ball(q*(S*L+(M+2)*d)))
    C+=16*d+3*d*up_log_bound(ball(18*L+12))
    C+=2*order*(8+up_log_bound(ball(24*L+20)))
    C+=up(ball(3*L+5))+2*left_rate
    H=2800
    # Weight of the left vertical boundary.  Verify by integer arithmetic
    # (the base of the right rate is not rounded to a power of two).
    theta=(B+BETA)/(B+L)
    k,h=theta.numerator,theta.denominator
    assert 2**left_rate>right_rate
    if (1<<(k*left_rate))*right_rate**(h-k)>target**h:
        return None
    density,cost=blaschke(B,L,cert['pole_orders'])
    barrier=up(A*(ball(B+BETA)*(1+(ball((L+B)/(B-BETA))).log())+2*ball(BETA)))
    assert C>H
    base=up(ball(H+theta*(C-H)))
    # The common analytic scale G, beta0/b, the b-circle and the finite
    # number of slopes and logs are reinstated after interpolation.
    overhead=64
    return dict(target=target,left=str(-L),right=str(B),old_exponent=left_rate,
                left_intercept=C,right_intercept=H,theta=str(theta),density=density,
                blaschke=cost,barrier=barrier,interpolated=base,post=overhead,
                exponent=cost+barrier+base+overhead)
def table(cut,a,cert):
    B=F(BIG[cut])+SHIFT
    f=a['mellin']
    result={}
    for target in TARGETS:
        start=max(32,int(float(B+BETA)*(f['max_weight']*(f['unit_radius_inverse']-1).bit_length()+4)/
                         (float((arb(target)/RAY[cut]).log()/arb(2).log())))-8)
        for j in range(start,2000):
            v=budgets(cut,a,cert,j,target)
            if v is not None:
                result[target]=v;break
        assert target in result
    return result
def build():
    a=json.loads((results/'v20rconv_global.json').read_text(encoding='utf8'))
    from v20rad_bound_domains import certificate
    from v20rconv_global import inputs,stats
    out={'collar_checks':certificate()['checks']}
    for cut in ['RR','RV','UV']:
        P=a[cut]['mellin']
        assert all(P[k]==v for k,v in stats('mellin',cut).items())
        assert P['unit_radius_inverse']==4*24*P['entries']*P['dim']*P['ratio']
        W,r,u,m,S=inputs(cut)
        assert W<2**116 and r<=4 and u<=5 and m<=5 and S<2**33
        assert P['cones']<=2**22 and P['max_shift']<=7 and P['dim']<=10
        cert=support(cut,P)
        cert['source']=[W,r,u,m,S]
        cert['hashes']={f:sha256((results/f).read_bytes()).hexdigest() for f in
                      ('v20_'+cut+'.jsonl.gz','v20_M'+cut+'.jsonl.gz','v20degrees_mellin_'+cut+'.json.gz')}
        cert['budgets']=table(cut,a[cut],cert)
        print(cut,cert['budgets'],flush=True)
        out[cut]=cert
    return out
if __name__=='__main__':
    with ctx.workprec(160):
        out=build()
    (results/'v20rad_bound.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

