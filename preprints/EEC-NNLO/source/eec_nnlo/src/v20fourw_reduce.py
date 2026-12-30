"""Colour dipoles Cg,Cm,Cu projected onto two fixed detectors.
Azimuthal partial fractions and conditional integration by parts, b=-epsilon.
All rational arithmetic is exact. The formal variable x here denotes u/A.
"""
from v20four_reduction import Rat,lift,ring,one,Q,g,b,x as X,y as Y,A,B,m,root,encode,Algebra
from v20four_gpl import split,root_t,at_t,degree
from collections import defaultdict,Counter
from itertools import permutations
from functools import lru_cache
from math import prod,comb
import time,gzip,json

x=Rat(ring.gen(4))
Z=(g*m/(A*B)).reduce()
d=(4*B**2*Z*(1-Z)).reduce()
u=A*x
C=(B*(Z+(1-2*Z)*x)).reduce()
mid={6:C,10:B-C,7:g+u+C,11:1-m-u-C}
mid={j:v.reduce()for j,v in mid.items()}
q={i:(v**2-d*x*(1-x)).reduce()for i,v in mid.items()}
sg={6:1,10:-1,7:1,11:-1}
shift={6:0,10:B,7:-g-u,11:1-m-u}
basis=['FFF','FFA','FAA','FFf','FAf','S']
normals={3:g,5:u,9:A-u,12:m,13:A+m,14:B+m}
def deriv(R):
    return Rat(R.num.derivative(4)*R.den-R.num*R.den.derivative(4),R.den**2).reduce()

@lru_cache(None)
def read():
    from v11col import operator,pairs,edge,read as input4
    data=input4()
    # Only the three indicated orbits are needed. In particular the 4Cu
    # factor is used after symmetrizing x<->y in the measured energy integral.
    out={j:[defaultdict(lambda:ring.constant(0))for _ in basis]for j in (0,1,5)}
    U=ring.gen(4);V=ring.gen(5)
    sv=(g.num,U,A.num-U,V,B.num-V,m.num)
    code=[[operator(tag,l)for tag in ('RRg','RRq','RRi','RRs')]for l in range(6)]
    for perm in permutations(range(4)):
        o=[edge(perm[i],perm[j])for i,j in pairs]
        maps=[sv[i]for i in o]
        masks=[sum(1<<perm[i]for i in range(4)if w>>i&1)for w in range(16)]
        tab={}
        for name,groups in data.items():
            tab[name]=[(tuple(sorted(masks[t]for t in den)),P.compose(*maps,-b.num))for den,P in groups.items()]
        for j in out:
            for L in code[o.index(j)]:
                for col,row in L.items():
                    R=out[j][basis.index(col)]
                    for var,coef in row.items():
                        for den,P in tab[var]:R[den]+=P*Q(coef)/4
    return {j:[{den:p for den,p in r.items()if p}for r in rows]for j,rows in out.items()}

def as_var(P,i):
    ret=defaultdict(dict)
    for h,c in P.terms():
        k=int(h[i])
        a=tuple(h[:i])+(0,)+tuple(h[i+1:])
        ret[k][a]=c
    return {j:ring.from_dict(a)for j,a in ret.items()}
def swap(R):
    a=list(ring.gens());a[0],a[4]=a[4],a[0]
    return Rat(R.num.compose(*a),R.den.compose(*a))
def parts(R):
    return [(None if u is None else swap(u),n,swap(p))for u,n,p in split(swap(R.reduce()))]

def az(row):
    # v^i partial fractions at fixed u. C_{i,1}, C_{i,2} multiply
    # 1/(C_i + s_i D cos phi), 1/(C_i + s_i D cos phi)^2 respectively.
    acc=defaultdict(list)
    moments=[Rat(1),C,C**2+d*x*(1-x)/(2+2*b),C**3+3*C*d*x*(1-x)/(2+2*b)]
    for den,P in row.items():
        cd=prod(normals[i]for i in den if i in normals)
        p={j:sum(u**n*a for n,a in as_var(t,4).items())for j,t in as_var(P,5).items()}
        p={j:r.reduce()for j,r in p.items()}
        c=Counter(i for i in den if i in mid)
        fac=prod(sg[i]**n for i,n in c.items())
        for i,n in c.items():
            a=lift(shift[i])
            P0=sum(r*a**j for j,r in p.items())
            P1=sum(j*r*a**(j-1)for j,r in p.items()if j)
            D0=prod((a-shift[k])**q for k,q in c.items()if k!=i)
            acc[i,n].append((P0*sg[i]**n/(cd*D0*fac)).reduce())
            if n==2:
                R=P1-P0*sum(q/(a-shift[k])for k,q in c.items()if k!=i)
                acc[i,1].append((R*sg[i]/(cd*D0*fac)).reduce())
            assert n<=2
        deg=max(p)-sum(c.values())
        if deg>=0:
            # expansion of the denominator at infinity
            r=[Rat(1)]+[Rat(0)]*deg
            for i,n in c.items():
                for _ in range(n):
                    for j in range(1,deg+1):r[j]+=r[j-1]*shift[i]
            acc[0,0].append((sum(moments[j]*p.get(max(p)-k,0)*r[deg-j-k]
                for j in range(deg+1)for k in range(deg-j+1))/(cd*fac)).reduce())
    return {k:sum(row).reduce()for k,row in acc.items()if sum(row)}

def info(r):
    return (len(r.num),len(r.den),int(r.num.degrees()[4]),[(str(f),int(n))for f,n in r.den.factor()[1]if f.degrees()[4]])
def inspect(j):
    row=read()[1][j]
    print('input',len(row),sum(len(p)for p in row.values()),flush=True)
    a=az(row)
    for k,r in a.items():
        print(k,info(r),flush=True)
        i,n=k
        if n==2:print('R2/Q',info((r/q[i]).reduce()),flush=True)
if __name__=='__main__':
    import sys
    for j in map(int,sys.argv[1:]):inspect(j)

poles=[None,Rat(0),Rat(1),-g/A,-Y/A,1+g/A,1+Y/A]
def classify(a):
    if a is None:return 0
    for j,v in enumerate(poles[1:],1):
        if not (a-v):return j
    raise ValueError(str(a.num),str(a.den))
def partial(r):
    if not r:return {}
    return {(classify(a),n):p for a,n,p in parts(r)}
def raw(h,n):
    return x**n if h==0 else (x-poles[h])**(-n)
def add(row,k,s):
    if not s:return
    q=row.get(k,Rat(0))+s
    if not q:row.pop(k,None)
    else:row[k]=q

@lru_cache(None)
def double(i,h,n):
    # Eliminate the quadratic in the azimuthal average of P_i^(-2)
    # by adding a total derivative of r x^(2b) (1-x)^b F_i.
    R=raw(h,n);C=mid[i];Q=q[i]
    Qp=deriv(Q);Q2=deriv(Qp)/2
    disc=(Qp**2-4*Q*Q2).reduce()
    assert disc
    r=(-2*C*Qp*R/disc).reduce()
    m1=-4*(1-2*b)*Q2*C*R/disc -deriv(r)-b*r/x
    m0=2*b*R/disc*((1/x-1/(1-x))*Qp-4*Q2)
    return partial(m1),partial(m0)
@lru_cache(None)
def lower(i,h,n):
    C=mid[i];Q=q[i]
    D0=((1/x-1/(1-x))*C-2*deriv(C)).reduce()
    t=raw(h,n-1)
    f=partial(Q*deriv(t)+b*Q*t/x+(Rat(1)/2+b)*deriv(Q)*t)
    e=partial(b*D0*t)
    d=-1/f.pop((h,n))
    return ({k:(d*v).reduce()for k,v in f.items()},{k:(d*v).reduce()for k,v in e.items()})

def layers(a,verbose=False):
    out={};r0=partial(a.get((0,0),Rat(0)))
    for i in (6,10,7,11):
        r1=partial(a.get((i,1),Rat(0)))
        r2=a.get((i,2),Rat(0))
        if r2:
            if i in (6,10):
                s=(r2/q[i]).reduce()
                for k,v in partial((1-2*b)*mid[i]*s).items():add(r1,k,v)
                for k,v in partial(2*b*s).items():add(r0,k,v)
            else:
                for (h,n),c in partial(r2).items():
                    d,e=double(i,h,n)
                    for k,v in d.items():add(r1,k,c*v)
                    for k,v in e.items():add(r0,k,c*v)
        while True:
            h,n=max(r1,default=(0,0),key=lambda k:(k[1]-(k[0]!=0),k[0]))
            if n<=(h!=0):break
            c=r1.pop((h,n)).reduce()
            d,e=lower(i,h,n)
            for k,v in d.items():add(r1,k,c*v)
            for k,v in e.items():add(r0,k,c*v)
        out[i]={h:t.reduce()for (h,n),t in r1.items()if t}
        if verbose:print('reduced',i,[(h,info(r)[:2])for h,r in out[i].items()],flush=True)
    out[0]={k:t.reduce()for k,t in r0.items()if t}
    if verbose:
        print('R0',[(k,info(r)[:2])for k,r in out[0].items()],flush=True)
        for i,j,h,sign in ((6,7,3,1),(10,7,4,-1),(10,11,5,1),(6,11,6,-1)):
            r=(out[i].get(h,Rat(0))+sign*out[j].get(h,Rat(0))).reduce()
            print('shared',i,j,h,info(r)[:2],flush=True)
    return out

@lru_cache(None)
def ext(h):
    a=poles[h]
    return partial((2*b/x-b/(1-x))/(x-a))

def reduced(row):
    # Residual scalar integrals are beta functions. Apparent poles outside
    # [0,1] cancel after one more total derivative.
    r=layers(az(row))
    p=r.pop(0)
    for h in range(3,7):
        if (h,2) in p:
            c=p.pop((h,2))
            for k,t in ext(h).items():add(p,k,t*c)
        assert (h,1) not in p
    W=Rat(0)
    for (h,n),c in p.items():
        if h==0:e=b*prod((1+2*b+k)/(2+3*b+k)for k in range(n))
        elif h==1:e=(1+3*b)/2*prod((2+3*b-k)/(1+2*b-k)for k in range(2,n+1))
        else:
            assert h==2
            e=(-1)**n*(1+3*b)*prod((2+3*b-k)/(1+b-k)for k in range(2,n+1))
        W+=e*c
    # Pairs of poles on different azimuthal lines share a rational root.
    # Restore products 1/(v H) etc. for unmarked comparison.
    out={'N':W.reduce()}
    for i,j,h,sign in ((6,7,3,1),(10,7,4,-1),(10,11,5,1),(6,11,6,-1)):
        a=r[i].pop(h,Rat(0))
        assert not a-sign*(-r[j].pop(h,Rat(0)))
        if a:out[f'P{i}_{j}']=(A*a*(1 if j==7 else -1)).reduce()
    for i,L in r.items():
        for h,v in L.items():
            assert 0<=h<=2
            out[f'I{i}_{h}']=v
    return {k:v for k,v in out.items()if v}

def unweighted(row,basis4):
    # Scalar angular integrals b <C_g>, b <C_m>.
    sums=defaultdict(list)
    for den,P in row.items():
        cd=prod(normals[i]for i in den if i in (3,12,13,14))
        indices=tuple(k for k in den if k not in (3,12,13,14))
        for j,R in as_var(P,5).items():
            for i,t in as_var(R,4).items():
                sums[indices].append(basis4.get(indices,i,j)*t/cd)
    T=sum(sum(K).reduce()for K in sums.values())
    mats=defaultdict(dict)
    for h,c in T.num.terms():
        assert sum(h[4:])<=1
        j=0 if not sum(h[4:])else h[4:].index(1)+1
        mats[j][tuple(h[:4])+(0,)*7]=c
    return {f'B{j}':Rat(ring.from_dict(d),T.den).reduce()for j,d in mats.items()}

def store():
    start=time.time();a=Algebra()
    src=read()
    result={}
    for j in (0,5,1):
        output=[]
        for c,row in enumerate(src[j]):
            v=reduced(row)if j==1 else unweighted(row,a)
            print(j,c,len(v),sum(len(q.num)+len(q.den)for q in v.values()),round(time.time()-start,2),flush=True)
            output.append({k:[encode(q.num),encode(q.den)]for k,q in v.items()})
        result[str(j)]=output
    data=dict(label='Exact rational angular projection of symmetrized C_g, C_m, C_u. For C_u include (u/A)^b inside the angular average.',
              vars=['x','y','g','b'],colors=basis,terms=result)
    with gzip.GzipFile(str(root/'results/v20fourw_reduce.json.gz'),'wb',mtime=0)as fp:
        fp.write(json.dumps(data,separators=(',',':')).encode())
def load():
    data=json.loads(gzip.decompress((root/'results/v20fourw_reduce.json.gz').read_bytes()))
    def P(p):
        return ring.from_dict({tuple(k)+(0,)*7:Q(w)for k,w in p})
    return {int(j):[{k:Rat(P(a),P(d))for k,(a,d)in row.items()}for row in rows]for j,rows in data['terms'].items()}
if __name__=='__main__' and len(sys.argv)==1:store()
