"""RR 4b branch candidate from an ultrasoft unmeasured spectator.
Variables (u2,v2)=(tau,a), (u3,v3)=(p,tau D), (u4,v4)=(tau U,tau V)."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import time,json
from itertools import combinations,permutations
from collections import defaultdict,Counter
from functools import lru_cache
from math import prod
from v20input import getlines,results
from v20backfan_uv import gamma,gcdred,plus,serial
from flint import fmpq as Q,fmpq_poly as P

# B=1+a, C=1+p, J=1+B U, K=D+C V, R=a+p D+2 sqrt(apD) c23
alphabet='apDUVBCJKR'
def x(label):return tuple(label.count(c)for c in alphabet)
def add(*args):return tuple(map(sum,zip(*args)))
def mul(k,a):return tuple(k*b for b in a)
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
zero=x('')
edges=[(1<<i)+(1<<j)for i,j in combinations(range(5),2)]
m0={3:'',5:'',9:'p',17:'U',6:'a',10:'D',18:'V',12:'ap',20:'aU',24:'pV',
    7:'B',11:'C',19:'',13:'pB',14:'aC',21:'J',26:'K',25:'p',22:'a',28:'ap',
    15:'BC',23:'B',27:'C',29:'pB',30:'aC',31:'BC'}
m0={m:x(v)for m,v in m0.items()}
power={m:int(m in (5,17,10,18,20,24,21,26))for m in m0}

def corrections(m):
    # tau coefficient relative to the leading monomial, excluding angular square terms
    if power[m]:
        terms={20:[('V',1)],21:[('V',1)],24:[('DU',1)],26:[('DU',1)]}.get(m,[])
    else:
        terms=[(s,1)for e,s in ((5,''),(10,'D'),(17,'U'),(18,'V'),(20,'aU'),(24,'pV'))if e&m==e]
        if m&12==12:terms.extend([('a',1),('pD',1),('R',-1)])
    return [(sub(x(q),m0[m]),w)for q,w in terms]
corr={m:corrections(m)for m in m0}

def groups():
    totals=Counter()
    for i,(e,terms)in enumerate(getlines('RR')):
        for perm in permutations((2,3,4)):
            p=(0,1,*perm)
            def shift(j):return sum(1<<p[a] for a in range(5) if j>>a&1)
            ext=Counter(map(shift,e))
            if not (ext[21] and ext[26]):continue
            seg=tuple(map(shift,edges))
            G=defaultdict(lambda:P([0]))
            for c,j,w,n,d in terms:
                if sum(power[k]*int(t) for k,t in zip(seg,w))-sum(power[k]*h for k,h in ext.items())>-3:continue
                G[c,w]+=P([0]*j+[Q(n,d)])
            for (c,w),F in G.items():
                counts=Counter({k:-h for k,h in ext.items()})
                counts.update({k:int(t)for k,t in zip(seg,w)if t!='0'})
                val=sum(power[k]*h for k,h in counts.items())
                assert val in (-3,-4),(i,e,val,w)
                totals[val]+=1
                yield i,perm,c,val,counts,F

b=P([0,1]);h=b+1
def series(counts,n,extra):
    # coefficient with a common multiplier 1/h
    start=add(*(mul(t,m0[k])for k,t in counts.items()))
    if not extra:
        yield start,h
        return
    nu=-1-n-4*b
    S=3-n+b
    # exponential weight for the invariant sum.
    for m,t in list(counts.items())+[(31,-S)]:
        for shift,w in corr[m]:yield add(start,shift),h*t*w
    # W^nu after averaging the extra spectator's direction
    yield add(start,sub(x('UV'),x('R'))),nu*(h+nu-1)
    # average <c24^2>=<c34^2>=1/(2h), <c24 c34>=c23/(2h).
    for pair,s,rest in [((20,21),'aUV',(('R',1),('a',1),('pD',-1))),
                        ((24,26),'pDUV',(('R',1),('a',-1),('pD',1)))]:
        for m in pair:
            t=counts[m]
            if not t:continue
            for j in pair:
                coeff=t*(counts[j]-int(m==j))
                if coeff:yield add(start,sub(x(s),add(m0[m],m0[j]))),h*0+coeff
            for wt,sign in rest:
                yield add(start,sub(x('UV'+wt),add(m0[m],x('R')))),-t*nu*sign
    for m in (20,21):
        for j in (24,26):
            t=counts[m]*counts[j]
            if t:
                for wt,sign in [('R',1),('a',-1),('pD',-1)]:
                    yield add(start,sub(x('UV'+wt),add(m0[m],m0[j]))),h*0+t*sign

@lru_cache(None)
def betaform(n,vec):
    a,p,d,u,v,B,C,J,K,r=vec
    assert J<0 and K<0
    # D radial exponent k, numerator angle power nu, then t_a,t_p.
    k=2+d+v+K;nu=-1-n+r
    A=1+a+k+nu;T=1+p-k
    X=4-n+u-B;Y=4-n+v-C
    num=[(1+u,1),(-J-1-u,-1),(1+v,1),(-K-1-v,-1),
         (k,2),(1+nu,-3),(-k-nu,2),(A,-1),(X-A,3),(T,-1),(Y-T,3)]
    den=[(1,1),(1,1),(-J,0),(-K,0),(1-k,-1),(-nu,4),(1+k+nu,-1),(X,2),(Y,2)]
    f=[gamma(*z)for z in num]+[gamma(*z)[::-1]for z in den]
    a,b=(prod(s)for s in zip(*f))
    return gcdred((a,2*h*h*b))

def run():
    all_=defaultdict(lambda:(P([0]),P([1])))
    keys=defaultdict(set)
    cts=Counter()
    tab=defaultdict(lambda:P([0]))
    per=defaultdict(lambda:P([0]))
    for i,perm,c,val,counts,F in groups():
        cts[val]+=1
        keys[i].add(perm)
        for n in range(3+val,1):
            for vec,poly in series(counts,n,n-3-val):
                tab[c,n,vec]+=F*poly
    print('groups',len(keys),sum(map(len,keys.values())),cts,len(tab),flush=True)
    for (c,n,vec),poly in tab.items():
        if poly:
            p,q=betaform(n,vec)
            all_[c,n]=plus(all_[c,n],(p*poly,q))
    for k in sorted(all_):print(k,all_[k],flush=True)
    obj=dict(m=4,common='exp(-3*EulerGamma*b)*gamma(1-b)^2*gamma(1+3*b)^2*gamma(1-3*b)/gamma(1+4*b)',
             orientations={i:sorted(v)for i,v in keys.items()},
             counts=dict(cts),rational=[[c,n,serial(v)]for (c,n),v in sorted(all_.items())])
    (results/'v20backfan_four.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return obj
if __name__=='__main__':run()
