"""Exact partial-fraction coefficients of fixed-letter angle GPLs.

Each monomial is a rational multiple of
u^a (u-1)^b (u+1)^c (u-i)^d (u+i)^e i^f (pi^2)^g zeta(3)^h.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from itertools import permutations
from math import gcd,lcm
from pathlib import Path
import json,time
import sympy as s
from amplitude_qqg import ROOT,terms_for,reduction
from amplitude_angle import connection,FACT,CHANNELS,PERM
from amplitude_gpl import choose

ZERO=(0,)*8
ONE={ZERO:Q(1)}
def add(out,x,c=1):
    if c:
        for e,v in x.items():
            z=out.get(e,0)+v*c
            if z:out[e]=z
            elif e in out:del out[e]
    return out
def multiply(A,B):
    C={}
    for (a,b,c,d,e,f,g,h),p in A.items():
        for (a1,b1,c1,d1,e1,f1,g1,h1),q in B.items():
            key=(a+a1,b+b1,c+c1,d+d1,e+e1,f^f1,g+g1,h+h1)
            val=C.get(key,0)+(-p*q if f and f1 else p*q)
            if val:C[key]=val
            elif key in C:del C[key]
    return C
def power(A,n):
    if not n:return ONE
    if not A:
        assert n>0
        return {}
    (e,p),=A.items()
    return {tuple(x*n for x in e[:5])+(e[5]*n%2,0,0):p**n*(-1 if ((e[5]*n)//2)%2 else 1)}
def monomial(expr,u):
    expr=s.cancel(expr)
    if not expr:return {}
    roots=[0,1,-1,s.I,-s.I]
    exp=[0]*8
    c=s.Integer(1)
    for sign,p in zip((1,-1),expr.as_numer_denom()):
        fac,terms=s.factor_list(p,extension=s.I)
        c*=fac**sign
        for f,n in terms:
            g=s.Poly(f,u)
            assert g.degree()==1
            root=s.solve(f,u)[0]
            exp[roots.index(root)]+=sign*n
            c*=g.LC()**(sign*n)
    c=s.expand(c)
    if s.im(c):
        assert not s.re(c)
        c=s.im(c)
        exp[5]=1
    return {tuple(exp):Q(int(c.p),int(c.q))}
@lru_cache(None)
def geometry():
    u=s.Symbol('u')
    T=(1+u**2)/2
    r=T**2/u**2
    q=(1-u**2)/(2*u)
    points=(0,1,r,1+s.I*q,1-s.I*q,T)
    diff=[[monomial(i-j,u) for j in points] for i in points]
    factors=[monomial(x,u) for x in (1,1-r,-1,-1,r,1,r**3/8)]
    return diff,factors
@lru_cache(None)
def partial(e):
    diff,_=geometry()
    terms={}
    for a in range(-1,5):
        n=sum(e)+1 if a==-1 else -e[a]
        if n<=0:continue
        cs=[ONE]
        for b,r in enumerate(e):
            if b==a or not r:continue
            coeff=[]
            for k in range(n):
                v=power(diff[max(a,0)][b],k if a==-1 else r-k)
                coeff.append(add({},v,choose(r,k)))
            out=[{} for _ in range(n)]
            for k in range(n):
                for l in range(min(len(cs),k+1)):
                    add(out[k],multiply(cs[l],coeff[k-l]))
            cs=out
        for k,v in enumerate(cs):
            if v:terms[a,n-k-1 if a==-1 else k-n]=v
    return terms
@lru_cache(None)
def source(exp):
    diff,fac=geometry()
    scale=fac[-1]
    for x,k in zip(fac,exp):scale=multiply(scale,power(x,k))
    e=tuple(b+sum(q*f[k] for q,f in zip(exp,FACT)) for k,b in enumerate((2,2,-3,0,0)))

    return {k:multiply(scale,v) for k,v in partial(e).items()}
@lru_cache(None)
def propagate(a,n,b):
    e=[0]*5
    e[b]-=1
    e[max(a,0)]+=n
    return partial(tuple(e))
@lru_cache(None)
def at_T(a,n):
    return power(geometry()[0][5][max(a,0)],n)
@lru_cache(None)
def at_0(a,n):
    return power(geometry()[0][0][max(a,0)],n)
def compute(perm,channel):
    states,idx,_=reduction(channel)
    A,B=connection(perm,channel)
    d=len(states)
    R=[defaultdict(dict) for _ in states]
    order=perm+tuple(i+3 for i in perm)
    for row,hg,c,p2,z3 in terms_for(channel):
        exp=[0]*6
        for i,j in enumerate(order):exp[j]=row[i]
        dest=R[idx[hg]]
        for k,atom in source(tuple(exp)).items():
            if p2 or z3:atom={e[:6]+(p2,z3):q for e,q in atom.items()}
            add(dest[k],atom,c)
    return reduce_rows(R,A.tolist())
def reduce_rows(R,edges):
    d=len(R)
    PT=[{} for _ in range(d)]
    Qp=[[{} for _ in range(d)] for j in range(5)]
    adj=defaultdict(list)
    for i,j,b,c in edges:adj[i].append((j,b,c))
    for i in reversed(range(d)):
        P=defaultdict(dict)
        for (a,n),coeff in R[i].items():
            if a==0 and n<0:
                assert not canonical(coeff),'uncancelled source pole'
                continue
            if n==-1:add(Qp[a][i],coeff)
            else:
                add(P[a,n+1],coeff,Q(1,n+1))
                if a>0:add(P[-1,0],multiply(coeff,at_0(a,n+1)),-Q(1,n+1))
        for (a,n),coeff in P.items():
            add(PT[i],multiply(coeff,at_T(a,n)))
            for j,b,c in adj[i]:
                for key,atom in propagate(a,n,b).items():
                    add(R[j][key],multiply(coeff,atom),-c)
    return [PT]+Qp
def gluons():
    import amplitude_gpl as g
    R=[defaultdict(dict) for _ in g.BASIS]
    for key,val in source((0,)*6).items():add(R[0][key],val,-2)
    for i in range(3):
        x,y,w=i,(i+1)%3,(i+2)%3
        for term in g.INPUT:
            h,k,l=term['powers']
            idx=g.BASIS.index(tuple(sorted((x,)*h+(y,)*k+(i+3,)*l)))
            e=[0]*6
            a,b,c=term['denominators']
            e[x+3],e[y+3],e[w]=-a,-b,-c
            for scale,j,m in term['numerator']:
                e[x],e[y]=j,m
                for key,val in source(tuple(e)).items():add(R[idx][key],val,-scale)
    return reduce_rows(R,g.A)
@lru_cache(None)
def expand_mono(e):
    """Integer real & imaginary coefficients of product (u-root)^exp."""
    re,im=[1],[0]
    for (a,b),n in zip(((0,0),(-1,0),(1,0),(0,-1),(0,1)),e):
        assert n>=0
        for j in range(n):
            r,t=[0]+re,[0]+im
            for i,(p,q) in enumerate(zip(re,im)):
                r[i]+=p*a-q*b
                t[i]+=p*b+q*a
            re,im=r,t
    return re,im

def trim(x):
    while x and x[-1]==0:x.pop()
    return x
def divide(x,poly):
    k=len(poly)-1
    a=x[:]
    if not x:return []
    if len(a)<=k:return None
    q=[0]*(len(a)-k)
    for j in reversed(range(len(q))):
        q[j]=a[j+k]
        for i,b in enumerate(poly):a[j+i]-=q[j]*b
    return trim(q) if not any(a) else None
def canonical(poly):
    groups=defaultdict(dict)
    for e,c in poly.items():
        if c:groups[e[6:]][e[:6]]=c
    out={}
    for key,q in groups.items():
        m=[min(0,min(col)) for col in zip(*q)]
        m[3]=m[4]=min(m[3],m[4])
        den=lcm(*(v.denominator for v in q.values()))
        d=1+max(sum(a-b for a,b in zip(e[:5],m)) for e in q)
        re=[0]*d
        im=[0]*d
        for e,c in q.items():
            r,t=expand_mono(tuple(a-b for a,b in zip(e[:5],m)))
            h=int(c*den)
            if not e[5]:
                for j,v in enumerate(r):re[j]+=v*h
                for j,v in enumerate(t):im[j]+=v*h
            else:
                for j,v in enumerate(t):re[j]-=v*h
                for j,v in enumerate(r):im[j]+=v*h
        trim(re)
        trim(im)
        if not re and not im:continue
        for k,div in enumerate([[0,1],[-1,1],[1,1],[1,0,1]]):
            while m[k]<0:
                p=divide(re,div)
                if p is None:break
                b=divide(im,div)
                if b is None:break
                re,im=p,b
                m[k]+=1
        g=gcd(den,*re,*im)
        out[key]=(tuple(-j for j in m[:4]),den//g,tuple(j//g for j in re),tuple(j//g for j in im))
    return out
def generate():
    import amplitude_gpl as g
    import gzip
    start=time.perf_counter()
    index={}
    data={'variable':'u=sqrt(z)/(1+sqrt(1-z))','roots':['0','1','-1','+i','-i'],
          'poles':['0','1','1/z','1+i*sqrt(1/z-1)','1-i*sqrt(1/z-1)'],
          'rows':['P(T)','Q1','Q2','Q3'],'Q0':'zero','Q4':'conjugate(Q3)',
          'records':'[basis index, power of pi^2, power of zeta3, coefficient index]',
          'coefficients_format':'[[a,b,c,d],n,Re,Im] = (Re(u)+i Im(u))/(n u^a (u-1)^b (u+1)^c (1+u^2)^d), ascending polynomial coefficients',
          'channels':{}}
    for ch in [*CHANNELS,'ggg']:
        table={}
        basis=g.BASIS if ch=='ggg' else reduction(ch)[0]
        for perm in ([PERM[0]] if ch=='ggg' else PERM):
            computed=gluons() if ch=='ggg' else compute(perm,ch)
            P,Q0,Q1,Q2,Q3,Q4=[[canonical(v) for v in row] for row in computed]
            assert not any(Q0)
            for a,b in zip(Q3,Q4):
                assert set(a)==set(b)
                for key,(powers,n,r,t) in a.items():
                    assert b[key]==(powers,n,r,tuple(-j for j in t))
            table[''.join(map(str,perm))]=rows=[]
            for row in (P,Q1,Q2,Q3):
                rows.append([])
                for j,rec in enumerate(row):
                    for (k,l),val in sorted(rec.items()):
                        if row is not Q3:assert not val[3]
                        if val not in index:index[val]=len(index)
                        rows[-1].append([j,k,l,index[val]])
        data['channels'][ch]={'basis':basis,'permutations':table}
        print(ch,len(index),time.perf_counter()-start,flush=True)
    data['coefficients']=list(index)
    path=ROOT/'results'/'amplitude_angle_coefficients.json.gz'
    raw=json.dumps(data,default=lambda n: int(n) if isinstance(n,s.Integer) else n,separators=(',',':')).encode()
    path.write_bytes(gzip.compress(raw,mtime=0))
    print('functions',len(index),'bytes',len(raw),path.stat().st_size)
if __name__=='__main__':generate()
