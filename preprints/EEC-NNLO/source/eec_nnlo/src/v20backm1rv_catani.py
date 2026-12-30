"""Large-chi coefficients from the fixed-momentum CDR double and simple poles."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_moment import *
from v11col import operator,pairs,edge,read
from itertools import permutations
from pathlib import Path
import time,json
from v20input import ROOT
DST=ROOT/'build/v20backm1rv'
G0=(0,)*5
@cache
def sources():
    data=read()
    D=defaultdict(Q)
    for perm in permutations(range(4)):
        o=[edge(perm[i],perm[j])for i,j in pairs]
        masks0=[sum(1<<perm[i]for i in range(4)if w>>i&1)for w in range(16)]
        for name,groups in data.items():
            for den,P in groups.items():
                h=Counter(masks0[m]for m in den)
                for a,w in P.terms():
                    j=int(a[-1])
                    if j>1:continue
                    num=Counter({MASK[k]:int(v)for k,v in zip(o,a)if v})
                    num.subtract(h)
                    p=plus(POWERS,masks(num))
                    x=(-1)**j*w/4
                    if name in 'FADE':D[-1,('F','A','D','E').index(name),j,p]+=x
                    if j:continue
                    for m in (0,1,5):
                        key=o.index(m)
                        for src in ('RRg','RRq','RRi','RRs'):
                            for c,mix in operator(src,key).items():
                                if name in mix:D[m,colors.index(c),0,p]+=x*mix[name]*(4 if m==1 else 1)
    return {k:v for k,v in D.items()if v}
def kernel(z):
    for (m,c,j,p),x in sources().items():
        if m==-1:
            if z<0:yield (c,j),p,RATES,G0,R(x/2)
        elif z>=0:
            r=plus(RATES,masks({MASK[m]:z}))
            yield (c,j),p,r,G0,R(x/2)
def calc(z):
    start=time.monotonic()
    D=canonical(terms(kernel(z)))
    print('Gauss',z,len(D),round(time.monotonic()-start,2),flush=True)
    rows=value(D,0)
    print('Catani',z,len(rows),round(time.monotonic()-start,2),flush=True)
    return [[c,j,p,str(w)]for ((c,j),p),w in sorted(rows.items())]
def sample(z):
    fn=DST/f'cat_{z}.json'
    if not fn.exists():fn.write_text(json.dumps(calc(z),indent=1)+'\n',encoding='utf8')
    return {(c,j,p):s.sympify(w)for c,j,p,w in json.loads(fn.read_text(encoding='utf8'))}
def mono(c,p,Z,j):
    F,A,D,E=[Z.get((i,j,p),s.S.Zero)for i in range(4)]
    return [2*F+4*E,2*F+2*A-2*E,2*A,4*D,0,0,0][c]
def coll(c,p,Z):
    F,A,D,E=[Z.get((i,0,p),s.S.Zero)for i in range(4)]
    return [3*F+6*E,3*A-s.Rational(20,3)*E,s.Rational(11,6)*E,6*D+s.Rational(4,3)*E,
            -s.Rational(11,3)*D-s.Rational(2,3)*E,s.Rational(4,3)*D,0][c]
def slope(c,p,Z,V):
    # A labelled fixed-pair dipole changes at most two open endpoints.
    # After multiplying by (1+z)^2 the [sigma^p] moment has degree <=p+5.
    # Sharper degree bound p+5 is safe even when a shifted endpoint vanishes.
    if p< -3:return s.S.Zero
    z=s.Symbol('z')
    X=list(range(p+6))
    g=[V[k].get((c,0,p),s.S.Zero)*(1+k)**2 for k in X]
    assert s.expand(g[0]-mono(c,p,Z,0))==0,(c,p,g[0],mono(c,p,Z,0))
    v=sum(f*s.prod((z-i)/(k-i)for i in X if i!=k)for k,f in zip(X,g))
    for k in set(V)-set(X):assert not s.expand(v.subs(z,k)-V[k].get((c,0,p),0)*(1+k)**2),(c,p,k)
    return s.expand(s.diff(v,z).subs(z,0)-2*g[0])
def answer(V,Z):
    D={}
    for c in range(7):
        for d in range(2,6):
            D[c,-d,2-d]=s.expand(-mono(c,2-d,Z,0))
            D[c,-d,1-d]=s.expand(mono(c,1-d,Z,0)-mono(c,1-d,Z,1)+coll(c,1-d,Z)-slope(c,2-d,Z,V))
    return D
def save():
    DST.mkdir(parents=True,exist_ok=True)
    Z=sample(-1);V={i:sample(i)for i in range(7)}
    D=answer(V,Z)
    rows=[[c,p,q,str(w)]for (c,p,q),w in sorted(D.items())if w]
    print(rows,flush=True)
    (results/'v20backm1rv_catani.json').write_text(json.dumps(dict(scope='large-chi, b^p chi^q, fixed-momentum poles',terms=rows),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':save()
