"""Reduction of all remaining 1+3 box Mellin moments to five coupled scalar functions."""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from math import comb,prod
from flint import fmpq_mpoly_ctx,fmpq
from v20rv_table import read,root
import time
R=fmpq_mpoly_ctx.get(('s','b'))
s,b=R.gens()
one=R.constant(1)
B=b-1;D=5*b;K=-6-3*b
alpha=D-s;beta=K+s
X=s+2;Y=2-b
zero=(0,0); da=(1,0); db=(0,1);dab=(1,1);dbb=(0,2)
basis=(zero,da,db,dab,dbb)
def rise(x,n):
    assert n>=0
    return prod((x+j for j in range(n)),start=one)

def boxgroups(T):
    grp=defaultdict(lambda:defaultdict(lambda:0*one))
    for c,k,m,a,p,t,g,d,w in T:
        if len(k)!=3:continue
        assert g==2
        for i,j in combinations(range(3),2):
            l=3-i-j
            if t==j:i,j=j,i
            order=(2-l,2-j,2-i)
            grp[m,a,p,t==l,order][c]+=w*(4+2*b)**d
    return grp

def weight_shifts():
    # numerator below assumes common denominator den0 over m,nu.
    T=read()
    combos={(m,a)for c,k,m,a,p,t,g,d,w in T if len(k)==3}
    mn=min(sum(a)+2*m for m,a in combos)
    mx=max(sum(a)+2*m for m,a in combos)
    assert mn==0 and mx==3
    return rise(2*b,3),{(m,a):rise(2*b+sum(a)+2*m,3-sum(a)-2*m)for m,a in combos}

@lru_cache(None)
def ladder(v,k):
    # coefficients of (E)_k j_(E+k), keys u^n times {1 or j_E}
    assert k>=0
    if k==0:return {(0,1):one}
    E=(alpha,beta)[v]
    row={(n-1,l):w*(B+E+k-1)for (n,l),w in ladder(v,k-1).items()}
    row[-1,0]=-rise(E,k-1)
    return row

@lru_cache(None)
def jet(v,dt,c,a):
    # J(B+a,1+c,E+dt), divided by Gamma(B+1)Gamma(E)
    E=(alpha,beta)[v]
    row=defaultdict(lambda:0*one)
    for i in range(a+c+1):
        pref=(-1)**i*comb(a+c,i)*rise(B+E+dt-c+i,a+c-i)
        for (n,l),w in ladder(v,dt-c+i).items():row[n,0,l]+=pref*w
    for _ in range(c):
        out=defaultdict(lambda:0*one)
        for (n,k,l),w in row.items():
            if n:out[n-1,k,l]+=n*w
            if k:out[n,k-1,l]-=k*w
            if l:
                out[n-1,k,1]-=(B+E)*w
                out[n,k-1,1]-=B*w
                out[n-1,k-1,0]+=w
        row=out
    # Eliminate apparent powers of (1-u) in the derivative representation.
    for k in range(-c, int(a>0)):
        for l in (0,1):
            if k==0 and l==0:continue
            tab={n:w for (n,t,m),w in row.items() if t==k and m==l}
            if not tab:continue
            z=0*one
            for n in range(min(tab),max(tab)+1):
                z+=row.pop((n,k,l),0*one)
                row[n,k+1,l]+=z
            assert not z,(v,dt,c,a,k,l)
    return {k:w for k,w in row.items()if w}

@lru_cache(150)
def scalar(m,a,v,d1,d2,d3):
    # v[e] = 0 for measured edge, 1 otherwise; d_i offsets from alpha, beta.
    p=jet(v[0],d1,a[2],m+a[3]);q=jet(v[2],d3,a[1],m+a[0])
    h=rise((alpha,beta)[v[1]],d2)
    out=defaultdict(lambda:0*one)
    for (n,k,l),w in p.items():
        for (n1,k1,l1),w1 in q.items():
            z=l*(1-v[0])+l1*(1-v[2])
            power=k+k1-m
            assert power>=int(bool(l+l1))-1
            for j in range(max(power,0)+1):
                out[n+n1+j,min(0,power),(z,l+l1-z)]+=(-1)**j*comb(max(power,0),j)*w*w1
    return {k:w*h for k,w in out.items()if w}

def make(T):
    t0=time.time()
    den0,pref=weight_shifts()
    grp=boxgroups(T)
    print('groups',len(grp),flush=True)
    # Int I_delta uses Gamma(s+2+sum(delta)); denominator normalized to Gamma(s+4).
    # /Gamma(s+kappa) is handled by division by (beta)_5 in the common kernel.
    den=den0*rise(beta,6)
    h=beta+5
    result=defaultdict(lambda:defaultdict(lambda:0*one))
    for count,((m,a,p,third,order),cc) in enumerate(grp.items()):
        v=tuple(int(order[0]!=l) for l in range(3))
        if not third:
            ins=[(0,1,-1,-1,(h-1)*h),(0,1,-1,0,-(h-1)*h)]
        else:
            ins=[(1,0,0,0,h),(2,0,0,0,h**2),(2,0,1,0,-s*h),
                 (2,0,0,1,-s*h),(2,0,1,1,s*(s+1))]
        for kind,i,j,l,w in ins:
            shifts=[0]*3
            shifts[order[0]]=i;shifts[order[1]]=j;shifts[order[2]]=l
            delta=i+j+l
            ds=tuple(4+v[n]+shifts[n]-p[n]for n in range(3))
            a0=w*pref[m,a]*rise(s+2+delta,2-delta)
            co={c:u*a0 for c,u in cc.items()}
            scalar_terms=scalar(m,a,v,*ds)
            for (n,k,z),q in scalar_terms.items():
                dest=result[n+delta,k,z]
                for c,r in co.items():dest[kind,c]+=r*q
        if count%500==0:print(count,len(result),scalar.cache_info(),round(time.time()-t0,2),flush=True)
    return den,result

def reduce(den,data):
    # Integral u^(X+n-1)(1-u)^(Y+m-1) j_alpha^i j_beta^j du.
    # The only negative m after collecting jets occurs for i=j=0.
    empty=lambda:defaultdict(lambda:0*one)
    out=defaultdict(empty)
    def move(new,old,fac):
        for key,w in old.items():new[key]+=fac*w
    for (n,m,z),row in data.items():
        assert m==0 or (m==-1 and z==zero)
        move(out[n,z],row,X+n+Y-1 if m else Y-1)
    den*=Y-1
    lo=min(n for n,z in out);hi=max(n for n,z in out)
    def lower(z):
        i,j=z
        if i:yield (i-1,j),i
        if j:yield (i,j-1),j
    for n in list(range(lo,0))+list(range(hi,0,-1)):
        p=n if n<0 else n-1
        for z in reversed(basis):
            row=out.pop((n,z),None)
            if not row:continue
            i,j=z
            E=i*alpha+j*beta
            L=X+p-E-(i+j)*B
            R=X+p+Y-E
            g=L if n<0 else R
            den*=g
            for k,r in out.items():
                for h in r:r[h]*=g
            move(out[n+1 if n<0 else n-1,z],row,R if n<0 else L)
            for d,u in lower(z):
                move(out[p,d],row,-u if n<0 else u)
    return den,{(z,kind,c):w for (n,z),q in out.items()for (kind,c),w in q.items()if w}

def save(den,out):
    import gzip,json
    common=den
    for p in out.values():
        if common.is_constant():break
        common=common.gcd(p)
    den=den//common
    out={u:v//common for u,v in out.items()}
    print('degrees',den.degrees(),max(p.degrees()for p in out.values()),'factors',den.factor(),flush=True)
    def terms(p):return [[*map(int,e),str(v)] for e,v in p.terms()]
    data=dict(den=terms(den),num=[[z,k,c,terms(p)]for (z,k,c),p in sorted(out.items())])
    with gzip.open(root/'results/v20rv_box.json.gz','wt',encoding='utf-8')as f:json.dump(data,f)


if __name__=='__main__':
    from pathlib import Path
    t=time.time()
    den,data=make(read())
    print('raw',len(data),min(n for n,m,d in data),min(m for n,m,d in data),time.time()-t,flush=True)
    print('total monomials',sum(len(v)for x in data.values()for v in x.values()),flush=True)
    den,out=reduce(den,data)
    print('reduced',len(out),time.time()-t,flush=True)
    save(den,out)

