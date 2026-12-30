"""Partial fractions and endpoint Euler reduction over the three remaining axes."""
from v20rvjet_taylor import Taylor
from v20rvjet_fastpush import FastEuler,rational
from v20rvjet_euler import *
import v20rvjet_euler as E0
import v20rvjet_fastpush as E1
import v20rvjet_taylor as E2
import v20recoil367_push as H
from v20recoil367_raw import cached,root
from flint import fmpq_poly,ctx
import sys, json, gzip
RHO=Q(43,1000)
def grouped(L):
    # Factor by Horner before expanding the common numerator. Combining
    # factors one by one saves several orders of magnitude in the r integral.
    if len(L)<3:return rational(L)
    start=time.time()
    Z={}
    for p,v in L:
        if v:
            if p in Z:Z[p]+=v
            else:Z[p]=v
    Z={p:v for p,v in Z.items()if v}
    if len(Z)<3:return rational(list(Z.items()))
    ids=sorted({i for p in Z for i,n in p},key=lambda i:(-len(P[i]),i))
    L=[(dict(p),v)for p,v in Z.items()]
    lo={i:min(0,min(r.get(i,0)for r,v in L))for i in ids}
    def rec(E,idx):
        if len(E)==1:
            p,v=E[0]
            for j in ids[idx:]:
                n=p.get(j,0)-lo[j]
                if n:v=v*mon(j,n)
            return v
        if idx==len(ids):return sum((v for p,v in E),pool.constant(0))
        j=ids[idx]
        A=defaultdict(list)
        for p,v in E:A[p.get(j,0)].append((p,v))
        u=None
        for n in sorted(A,reverse=True):
            z=rec(A[n],idx+1)
            if u is None:u=z
            else:u=u*mon(j,k-n)+z
            k=n
        if u and k>lo[j]:u*=mon(j,k-lo[j])
        return u
    out=rec(L,0)
    if not out:return (),out
    pre=len(out)
    for i in reversed(ids):
        while lo[i]<0:
            v,r=divmod(out,mon(i,1))
            if r:break
            out=v;lo[i]+=1
    if time.time()-start>1:print('combined',len(L),pre,len(out),round(time.time()-start,2),flush=True)
    return tuple(sorted((j,n)for j,n in lo.items()if n)),out
@lru_cache(None)
def normpoly(g):
    return prod((fmpq_poly([t,2])for t in range(1,3+g)),start=fmpq_poly([1]))
def prec(n):
    global NQ,bcap
    ctx.cap=max(n+5,ctx.cap)
    NQ=n;bcap=E1.bvar**n
    for m in (E0,E1,E2):m.NQ=n;m.bcap=bcap
@lru_cache(None)
def fac(i):
    F=(H.r,1+H.r,H.y,H.t,H.Z,H.D,H.Q0,H.ks[i],H.h)
    return [factor(g)for g in F]
def weight(i,exp):
    p=();q=Q(1)
    for (u,r),m in zip(fac(i),exp):
        q*=u**m
        p=monadd(p,monscale(r,m))
    return p,q
def packsrc(mode,N=10,tags=None):
    labels,off,j0,T=cached()
    assert not off and j0==-2
    prec(N)
    u={}
    for (i,p,n,a,b,d,g,j),v in T.items():
        if i!=mode:continue
        # integer r power, (1+r), y, t, Z, D, Q, K_i, tag
        for (kh,kL,tag),c0 in v.terms():
            if tags is not None and int(tag)not in tags:continue
            e=(b,-2-a-b,d-1+(i%2)*(3+p),n,(1+i//2)*(3+p)+2*g-int(kL),-g,-j,-3-p,int(tag))
            if e not in u:u[e]=fmpq_poly()
            u[e]+=fmpq_poly([0]*int(kh)+[c0])
    W={}
    zz=fmpq_poly([1,1])
    for e,v in u.items():
        if not v:continue
        p,c=weight(mode,e)
        w=v(zz)*c*normpoly(-e[7]-3)
        val=Series([w(RHO)]if N==1 else w.coeffs(),prec=N)
        addterm(W,(p,0),val)
    return W
class Fixed:
    @lru_cache(None)
    def coeff(self,i,n):
        W=self.M[i]if n<0 else self.total
        D=-(eye(self.n)*(n+1)+W*RHO).inv()*RHO
        tab=defaultdict(list)
        G=[(l,v)for l,v in enumerate(self.M)if l!=i]
        if self.E.endpoint is not None:G.append((-1,-eye(self.n)))
        for l,V in G:
            for a,row in enumerate((D*V).tolist()):
                for k,v in enumerate(row):
                    if v:tab[a].append((l,k,Series([v],prec=1)))
        return tab
class FixedFast(Fixed,FastEuler):pass
class FixedTaylor(Fixed,Taylor):pass
def run(i,N=1,tags=None):
    E1.rational=E2.rational=grouped
    stamp=time.time()
    G=H.trial(i)
    W=packsrc(i,N,tags)
    print('packed',i,len(W),time.time()-stamp,flush=True)
    for j,e in enumerate(G):
        F=(FixedFast,FixedTaylor)if N==1 else (FastEuler,Taylor)
        inst=F[bool(j)](e)
        W=inst.run(W)
        print('after',e.name,len(W),time.time()-stamp,[(str(P[t]),min(v))for t,v in denom(W).items()if min(v)<0],flush=True)
    if tags is None:
        with gzip.open(root/f'build/v20recoil367/red{i}_{N}.json.gz','wt',encoding='utf8')as fp:
            json.dump([[[(str(P[t]),v)for t,v in key],k,[str(x)for x in a0.coeffs()]]for (key,k),a0 in W.items()],fp)
    return W
def denom(T):
    s0=defaultdict(list)
    for p,k in T:
        for i,n in p:s0[i].append(n)
    return s0
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3:]))or None)
