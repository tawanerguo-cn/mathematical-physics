"""Crossed RR four-leg faces, coefficient of z^(N-1+3b) in K units.
No external beam, or any positive multiplicity of beam 13.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb, prod
from time import perf_counter
import gzip,json,sys
import sympy as sy
from flint import fmpq as Q, fmpq_mpoly_ctx as Ctx
from v20input import results,ROOT,save_lines
from v20rfour import group_rows,generate,path,degree
from v20endFAtwin import common,mult
from v20jettwin_fraction import Beam
from v20jettwin_rational import Sphere,trim,cancel
from v20jettwin_reduce import Reduce,apart

folder=ROOT/'build'/'v20rftwin'
folder.mkdir(exist_ok=True)
groups={(13,14)+(15,)*i for i in range(3)}
tic=perf_counter()
def log(*a): print(round(perf_counter()-tic,2),*a,flush=True)

def inputs(N):
    """The compact table is a reproducible cache of the selected RR rows."""
    tmp=folder/f'input{N}.jsonl.gz'
    if not tmp.exists():
        src=group_rows(N) if path(N).exists() else generate(N,groups=groups)
        partial=tmp.with_suffix('.new')
        save_lines(partial,(t for t in src if t[0]in groups))
        partial.replace(tmp)
    with gzip.open(tmp,'rt',encoding='utf-8')as f:
        for row in f:
            I,J,T=json.loads(row)
            yield tuple(I),tuple(J),T

def geo(X,D,k):
    a,g,i,h,l=D
    z=k-1-sum(D)
    m=(1+X[0]-z-a-g,1+X[1]-z-i-h,X[2]-a-i-l,X[3]-g-h-l)
    assert min(m)>=0
    return z,m

def batches(N,mode,c):
    merged=defaultdict(lambda:defaultdict(dict))
    counts={}
    for I,J,T in inputs(N):
        if len(set(J))!=mode:continue
        k=I.count(15)
        assert J.count(14)==0 or mode==2
        n=0
        for color,j,X,D,a,d in T:
            if c!=color:continue
            n+=1
            z,m=geo(X,D,k)
            assert sum(m)==3+len(J)-degree(I,J,X) and z>=-N
            merged[J][k,m,tuple(D)][j]=Q(a,d)
        if n:counts[str((k,J))]=n
    return dict(merged),counts

def center(mean,comp,var,G,b,order):
    """Moments of the 1+2b-dimensional conditional unit vector."""
    ring=b.context()
    @lru_cache(None)
    def fun(i,j):
        out=ring.constant(0)
        for n in range((i+j)//2+1):
            t=sum(((-1)**r*comb(i,2*n-r)*comb(j,r)*mean**(i-2*n+r)*comp**(j-r)
                   for r in range(max(0,2*n-i),min(j,2*n)+1)),ring.constant(0))
            out+=t*var**n*prod(range(1,2*n,2))*prod((2*k+1+2*b for k in range(n,order//2)))
        return out*G**(order-i-j)
    return fun

def raw(N,terms):
    ring=Ctx.get(('x','r','q','p','d','U','V','b'))
    x,r,q,p,d,U,V,b=ring.gens()
    C=(1+x)*(q*x+r)
    G=4*q*(1-q)
    P=x*q*(x+r)
    R=r*(1+q*x)
    W=q*x*(1-r)
    Z=x*r*(1-q)
    E=P*U+R*V+W
    L=E-2*q*(x+r)*(1+x)*U
    M=E-2*(1+q*x)*(q*x+r)*V
    a=1-2*p
    h=1-2*d
    f=2*q-1
    mean=E*G-a*(L-f*M)-h*(M-f*L)
    var=(G-a**2-h**2+2*f*a*h)*(G*E**2-L**2-M**2+2*f*L*M)
    A=x*(q*x+r)*p
    B=r*(1+x)*d
    nbar=(C-A-B)*2*G-mean
    ns=max(m[2]+m[3] for _,m,D in terms)
    fc=max(sum(m)+k for k,m,D in terms)
    nsolve=center(mean,nbar,var,2*G,b,ns)
    @lru_cache(None)
    def pre(k,D):
        u,v,i,j,l=D
        w=k-1-sum(D)
        assert min(u,v+1,i+1,j+1,l+2,u+v+1,i+j+1,w+N)>=0
        return U**u*(1-U)**(v+1)*V**(i+1)*(1-V)**(j+1)*P**(u+v+1)*R**(i+j+1)*W**(l+2)*Z**(w+N)
    rows=defaultdict(lambda:ring.constant(0))
    for (k,m,D),coef in terms.items():
        rows[k,m]+=pre(k,D)*ring.from_dict({(0,)*7+(j,):v for j,v in coef.items()})
    pairs=defaultdict(lambda:ring.constant(0))
    for (k,m),v in rows.items():
        pairs[m[2:]]+=v*C**(fc-sum(m)-k)*A**m[0]*B**m[1]
    z=sum((nsolve(i,j)*v for (i,j),v in pairs.items()),ring.constant(0))
    nsolve.cache_clear()
    pre.cache_clear()
    return z,ns,fc

def rise(out,ell,i,atoms,cap):
    """Raise E_i=(1-Yd)^(-i) by 1+Y*dY/i, with q fixed."""
    x,r,q,b=atoms;C=x.context()
    H=q*x*(x+r);T=q*x+r
    mul=T*(x+r)
    nxt=[C.constant(0) for j in range(4)]
    for g,w in enumerate(out):
        nxt[g]+=w*(i*H-ell*mul-(i-1)*r*T)+w.derivative(1)*r*mul
    # The moving-pole row obeys Y dY I_B = -b sum_j B/(B-j)(R_j I_B-V_j).
    R=(((4,1),(0,3)),((4,-1),(12,-3)),((0,0),(-12,8)))
    V=(((1,0),(0,1)),((-1,0),(-3,0)),((0,0),(3,-1)))
    for a,L in enumerate((H,mul,T*x)):
        for g in range(2):
            w=b*L*out[2+g]
            for j in range(2):
                nxt[2+j]-=w*R[a][g][j]
                nxt[j]+=w*V[a][g][j]
    return [trim(w/i,cap) for w in nxt]

def canon(N,c,J,terms,cap):
    U=Beam(cap) if J else Sphere(cap)
    z,ns,fc=raw(N,terms)
    if not z:return
    log('raw',N,c,J,len(z),ns,fc)
    b=U.b
    D=prod((2*i+1+2*b for i in range(ns//2)),start=U.one)*8**ns
    Ctx4=Ctx.get(('x','r','q','b'))
    x,r,q,s0=Ctx4.gens()
    C=(1+x)*(q*x+r)
    H=(x+r)*(1+q*x)
    clusters=defaultdict(dict)
    for (i,j,k,p,d,u,v,m),num in z.terms():
        if m<cap:clusters[p,d,u,v][i,j,k,m]=num
    del z
    if not clusters:return
    ell=max(p+d for p,d,_,_ in clusters)+1 if J else 0
    a0=max(0,len(J)-1)
    def pol(v,k=0):
        return Ctx4.from_dict({(0,0,int(k),i):a for i,a in enumerate(v.coeffs()) if a})
    @lru_cache(None)
    def beam(p,d):
        out=[Ctx4.constant(0) for _ in range(4 if J else 2)]
        if J:
            for g,k,t,v in U.beam(p,d):
                out[g]+=pol(v,k)*(q*x+r)**t*r**(ell-t)
            for i in range(1,len(J)):out=rise(out,ell,i,Ctx4.gens(),cap)
        else:
            for k,g,v in U.gauss(7,p,d):out[g]+=pol(v,k)
        return out
    # Average over the spectator first, then over the initial direction.
    tmp=defaultdict(lambda:Ctx4.constant(0))
    for (p,d,u,v),P in clusters.items():
        Y=Ctx4.from_dict(P)
        for l,k,t in U.avg(u,v):tmp[p,d,l,k]+=Y*pol(t/D)
    out=defaultdict(lambda:Ctx4.constant(0))
    for (p,d,l,k),y in tmp.items():
        if not y:continue
        Y=trim(y,cap)
        for g,v in enumerate(beam(p,d)):
            if v:out[g,l,k]+=Y*v
    for g in range(4 if J else 2):
        for l in range(3):
            W={k:trim(v,cap)for (j,m,k),v in out.items()if j==g and m==l and v}
            if not W:continue
            h=max(W)
            poly=sum(v*C**k*H**(h-k)for k,v in W.items())
            if not poly:continue
            a=-(fc+1)-int(l==2)
            t=-(1+h)+int(l!=0)
            P=[-2-int(l==1)-N-a0,a,a,t-a0,t,-ell-N,-2-int(l==1),0,0,-ns-3-a0,-ns-int(l==1)-N,0]
            if (P[6]+P[10])%2:poly=-poly
            for i,d in enumerate([x,1+x,q*x+r,x+r,1+q*x,r,r-1,r-q,None,q,q-1,q+1]):
                if d is not None:poly,P[i]=cancel(poly,P[i],d)
            P[9]+=P[2]+P[4]
            key=(c,0,3*g+l) if J else (c,g,l)
            yield key,list(map(int,P)),[(tuple(map(int,m)),v)for m,v in poly.terms()]
    beam.cache_clear()
    for method in (U.gauss,U.gauss_u,U.avg):
        method.cache_clear()
    if J:
        for method in (U.shift0,U.moment,U.beam):method.cache_clear()

def save_step(name,rows):
    p=folder/f'{name}.jsonl.gz'
    tmp=p.with_suffix('.new')
    save_lines(tmp,([key,base,[[list(m),str(v)]for m,v in T]]for key,base,T in rows))
    tmp.replace(p)
def load_step(name):
    with gzip.open(folder/f'{name}.jsonl.gz','rt',encoding='utf-8')as f:
        for line in f:
            key,base,T=json.loads(line)
            yield tuple(key),base,[(tuple(m),Q(v))for m,v in T]

def label(N,mode,c):
    return f'v20rftwin_{N}_{mode}_{c}'
def ladder(N,mode,c,redo=False,custom=None):
    name=label(N,mode,c)
    p=(results if custom is None else folder)/f'{name}_rows.json'
    cap=5+mode
    if not redo and p.exists():return json.loads(p.read_text(encoding='utf-8'))
    batches0,counts=batches(N,mode,c) if custom is None else custom
    if not batches0:return dict(cap=cap,counts=counts,rows=[])
    mm=next((m for m in (2,1,0) if not redo and (folder/f'{name}_{m}.jsonl.gz').exists()),None)
    if mm is None:
        rows=[r for J,T in sorted(batches0.items()) for r in canon(N,c,J,T,cap)]
        mm=0
        save_step(name+'_0',rows)
    else:rows=list(load_step(name+'_'+str(mm)))
    R=Reduce(cap,106 if mode else 105)
    size=R.Y[-1][0].nrows()
    result=[]
    for m in range(mm,3):
        log(name,m,len(rows),sum(len(v[2])for v in rows))
        H=R.process(m,rows)
        if m==1:H=R.project(H)
        if m<2:
            rows=R.pack_level(m+1,H)
            save_step(name+'_'+str(m+1),rows)
        else:
            for (a,g,k),T in sorted(H.items()):
                assert g==0 and set(T)=={()}
                v=T[()]
                if R.nonzero(v):result.append([a,k//size,k%size,list(map(str,v.coeffs()))])
        del H
        R.rec.cache_clear()
        R.partial.cache_clear()
        apart.cache_clear()
    D=dict(cap=cap,counts=counts,rows=result)
    p.write_text(json.dumps(D,separators=(',',':'))+'\n',encoding='utf-8')
    return D

def contract(D,mode):
    n=D['cap']-1
    R,P=common(n,bool(mode))
    T=[sy.S.Zero]*(n+1)
    for c,k,l,poly in D['rows']:
        for i,p in enumerate(map(sy.Rational,poly)):
            if p:
                for j in range(n+1-i):T[j+i]+=p*R[k][j][l]
    return mult(P,T)
def solve(N,mode,c,redo=False):
    name=label(N,mode,c)
    D=ladder(N,mode,c,redo)
    log(name,'reduced',len(D['rows']))
    B=contract(D,mode)
    A=dict(N=N,mode=mode,c=c,counts=D['counts'],powers=list(range(1-len(B),1)),b=B,numbers=[str(sy.N(v,25))for v in B])
    (results/f'{name}.json').write_text(json.dumps(A,indent=1,default=str)+'\n',encoding='utf-8')
    log(name,'exact',B)
    return A
if __name__=='__main__':
    N,mode=map(int,sys.argv[1:3])
    for c in (list(map(int,sys.argv[3:])) or [6,3,4,0,1,2]):solve(N,mode,c)
