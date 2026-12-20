"""Specialize a fixed rational angular fibre of the full ordered tree, exactly."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import lcm,prod
from mpmath import mp
from flint import fmpq_mpoly_ctx,fmpz_mpoly_ctx,fmpq
from v20np5fa_kernels import archive,save,work
from v20np5fa_ray import tree_envelope
from v20np5fa_hard import select,scalars,charts
from v20np5fa_curve import parameters
Q=fmpq_mpoly_ctx.get(('Y','v'))
Z=fmpz_mpoly_ctx.get(('Y','v'))
def fibre(face=False,case='base',yface=False):
    assert case in ('base','arc','separate')
    c=select()[-1]if case!='separate'else next(t for t in charts()if tuple(t[:9])==(0,4,2,1,3,0,2,0,0))
    z=mp.mpf('.4' if case=='arc'else '.75')
    raw=[mp.one/3,mp.one/2,mp.zero if face else mp.mpf('.36'),mp.zero if yface else mp.mpf('.25'),mp.atan2(4,3)]
    return c,z,raw
def lift(a):
    # All external parameters are rational, including both phase components.
    b=Fraction(mp.nstr(a,72)).limit_denominator(10**10)
    assert abs(mp.mpf(b.numerator)/b.denominator-a)<mp.mpf('1e-55')
    return fmpq(b.numerator,b.denominator)
def inputs(c,z,raw):
    m,n,k,i,j=map(int,c[:5])
    Y,v=Q.gens()
    D=1+v*v
    def one(t):
        p,q,e,J=scalars(c,*raw,t)
        U,V,K=parameters(c,z,raw,t,(0,1,2))[:3]
        l=[U,V,K]
        for u in (k,i,j):
            l.extend([e[u]*abs(q[u])**2,e[u]*abs(p[u])**2])
        for a,b in combinations((k,i,j),2):
            l.append(e[a]*e[b]*abs(p[a]*q[b]-q[a]*p[b])**2)
        return l,J
    A,J=one(mp.zero);B,_=one(mp.pi/2);C,_=one(mp.pi)
    coeff=[lift(a)+lift(2*b-a-d)*v+lift(d)*v*v for a,b,d in zip(A,B,C)]
    U,V,K=coeff[:3]
    val={}
    def pair(a,b,w):val[tuple(sorted((a,b)))]=w
    P=Y*D-V
    R=K-Y*U
    pair(m,n,P*R)
    chi=Q.constant(0)
    for l,u in enumerate((k,i,j)):
        q,p=coeff[3+2*l:5+2*l]
        pair(m,u,Y*P*q)
        pair(n,u,R*p)
        chi+=p*q
    for w,(a,b)in zip(coeff[9:],combinations((k,i,j),2)):pair(a,b,Y*D*w)
    # s_ij = val_ij/(Y*D^2). Use a common integer normalization.
    scale=lcm(*(int(v.q)for f in val.values()for _,v in f.terms()))
    def integer(f):return Z.from_dict({tuple(t):int(k.p)*(scale//int(k.q))for t,k in f.terms()})
    return {a:integer(f)for a,f in val.items()},scale,(U,V,K,chi),lift(J*int(c[9]))

def symbolic(c,z,raw):
    m,n=map(int,c[:2])
    E,scale,geometry,J=inputs(c,z,raw)
    Y,v=Z.gens()
    remap=(0,4,1,2,3)
    def key(s):return tuple(sorted(remap[int(i)-1]for i in s))
    @lru_cache(None)
    def mass(s):return sum((E[k]for k in combinations(key(s),2)),Z.constant(0))
    norm,rows=archive()
    den=Counter()
    for d,_ in rows:den|=Counter(dict(d))
    assert den==Counter({'245':2,'45':2,'134':2,'34':2,'345':2,'1345':2,'2345':2,'25':1,'13':1})
    @lru_cache(500)
    def monomial(r):
        if not r:return Z.constant(1)
        s,k=r[-1]
        return monomial(r[:-1])*mass(s)**int(k)
    num=Z.constant(0)
    for d,terms in rows:
        add=sum((int(k)*monomial(f)for k,f in terms),Z.constant(0))
        add*=prod(mass(s)**int(k) for s,k in (den-Counter(dict(d))).items())
        num+=add
    # Multiply by the closed-chain edges. The surviving pair denominators
    # are 34 and 45 only (in the source labels).
    num*=mass('12')
    base=Z.constant(int(4*norm)*scale**3)*Y**4*(1+v*v)**6
    top,clusters=tree_envelope()
    polys={}
    for s,k in den.items():
        a=key(s)
        if len(s)==2:
            if k==2:base*=mass(s)
            continue
        d=mass(s)
        if n not in a:d=d//Y;base*=Y**k
        if m not in a and n not in a:base*=d**k
        else:polys[a]=d
    # Cancel the common content, including the apparent measured-soft pole.
    G=num.gcd(base)
    num=num//G;base=base//G
    e=min(int(k[0])for k,_ in base.terms())
    assert all(int(k[0])==e for k,_ in base.terms())
    base=base//Y**e
    assert e<=top[n]+1
    degree=sum(2*max(int(k[0])for k,_ in d.terms())for d in polys.values())+e+top[m]+1
    assert max(int(k[0])for k,_ in num.terms())<=degree-2
    return num,base,e,polys,geometry,J,top[m]+1

def pack(poly):
    d=max(int(k[0])for k,_ in poly.terms())
    w=max(int(k[1])for k,_ in poly.terms())
    out=[['0']*(w+1)for i in range(d+1)]
    for k,a in poly.terms():out[int(k[0])][int(k[1])]=str(a)
    return out
def key(case,flags):
    return 'bivariate'+(''if case=='base'else '_'+case)+(''if flags==15 else str(flags))
def run(face=False,case='base',yface=False):
    import time
    t=time.monotonic()
    with mp.workdps(95):
        c,z,raw=fibre(face,case,yface)
        num,base,e,polys,geometry,J,k=symbolic(c,z,raw)
        data=dict(z=float(z),chart=c.tolist(),coordinates=['1/3','1/2','0'if face else '9/25','0'if yface else '1/4','atan2(4,3)'],
            measure='dlog Y times s_ab*N5. Extra factors J/(2 z^2 (1-z) H^3) and chi are separate.',
            numerator=pack(num),constant=pack(base),zero_knots=k,power=e,masses={''.join(map(str,i)):pack(f)for i,f in polys.items()},
            geometry=[pack(f)[0]for f in geometry],J=str(J))
    print('bivariate',len(num),len(base),e,[(k,len(t))for k,t in polys.items()],time.monotonic()-t,flush=True)
    save(key(case,15-4*face-8*yface),data)
if __name__=='__main__':
    import sys
    for tag in (sys.argv[1:]or ['base']):
        for y in ((False,True)if tag=='separate'else (False,)):
            for x in (False,True):run(x,tag,y)
