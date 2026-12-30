"""Subleading pentagon pinches 0 and 3, before the final period contraction."""
if __name__=='__main__':
    from v20rfguard import guard
    guard(900)
from v20rmv_cut import fullterms,colors,results
from v20jpent_allzero import CommonEuler,base0,initial0,reversed_j
from v20jreik_solve import Energy,simple
from v20jpent_eik import b,R,combine,norm,mapx,add,put,gamma
from v20rnagsp_angular import angular
from v20rvjet_astage import grouped
from v20rvjet_ibp import addterm
from flint import fmpq_series as Series,ctx
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb
import gzip,json,sys,time,psutil,os
work=results.parent/'build'/'v20rnagsp'
work.mkdir(exist_ok=True,parents=True)
def rss():return psutil.Process().memory_info().rss//1048576
def stamp(*arg):print(*arg,'rss',rss(),'s',round(time.monotonic()-tic,2),flush=True)
tic=time.monotonic()
@lru_cache(None)
def hz(n,k):
    """Integrate t^(n-1+b)/(w+(1-w)t)^k. Keys encode w,1-w and basis (J,1)."""
    if k==0:return {(0,0,1):1/(b+n)}
    if k==1 and n==0:return {(-1,0,0):1/b}
    if k>1:
        c={(-1,0,1):R(1)/(k-1)}
        for (i,j,l),v in hz(n,k-1).items():put(c,(i-1,j,l),v*(k-1-b-n)/(k-1))
    elif n>0:
        c={(0,-1,1):1/(b+n-1)}
        for (i,j,l),v in hz(n-1,1).items():put(c,(i+1,j-1,l),-v)
    else:
        c={(-1,0,1):1/(b+n)}
        for (i,j,l),v in hz(n+1,1).items():put(c,(i-1,j+1,l),-v)
    return {t:v for t,v in c.items()if v}
@lru_cache(None)
def zero_eik(nu,eta,A):
    a,l,h=nu;k=1+eta
    L=2+a+l-A-k;M=1+h-A
    t,H=gamma(((A,-1),(L,1),(M,1)),((L+M,2),))
    out={}
    for j in range(l+1):
        for key,v in hz(1+a+j-A,k).items():put(out,key,v*((-1)**j*comb(l,j)))
    return t,H,{k:v for k,v in out.items()if v}
@lru_cache(maxsize=10000)
def natural(u,v):
    i=next(k for k,t in enumerate(u)if t)
    j=next(k for k,t in enumerate(v)if t)
    return i-j,Series(list(u[i:]),prec=8)/Series(list(v[j:]),prec=8)
def shifted(v):return natural(tuple(v.u.coeffs()),tuple(v.v.coeffs()))
@lru_cache(None)
def kernel(cut,det,g,p,q,f,A,nu,eta):
    j=reversed_j(det)if cut==0 else det
    ns=(f-A,p,q)if cut==0 else (p-A,q,f)
    M=tuple(int(j!=t)for t in (2,1,0))+(0,0,0)
    k,H=norm()
    J,G=angular(j,g,ns)
    if not J:return ()
    T={}
    if cut==0:
        d,B,Y=zero_eik(nu,eta,A)
        for (pw,i),u in J.items():
            term=mapx(add(M,pw))
            for (a,e,l),v in Y.items():
                put(T,(add(term,(0,0,a,e,0,0)),2*i+l),k*d*u*v)
    else:
        B,Y=simple(15,A,nu,eta+1)
        for (pw,i),u in J.items():
            for (t,l),v in Y.items():
                put(T,(mapx(add(M,add(pw,t))),3*i+l),k*u*v)
    reg=combine(H,G,B)
    return tuple((pw,i,reg,*shifted(t))for (pw,i),t in T.items()if t)


@lru_cache(None)
def multiplier(K):return Series([0]*K+[1],prec=8)
def table(data,cut,det,scale=4):
    terms={}
    levels=Counter()
    for pw,nu,eta,A,q0 in data:
        if not q0:continue
        p,q,f,x,y,r,L,M,Z,g=pw
        ex=(r+y+L-1-eta,x,r,y,Z,M)if cut==0 else (y+x+Z,r,y,x,M,L)
        v,a=shifted(q0)
        for t,i,H,u,d in kernel(cut,det,g,p,q,f,A,nu,eta):
            n=v+u+scale
            if n>=8:continue
            if n<0:raise ArithmeticError(('pre-v',n,cut,det,pw,A,nu,eta))
            levels[n-scale]+=1
            addterm(terms,(add(t,ex),i,H),a*d*multiplier(n))
    return {k:v for k,v in terms.items()if v.length()},levels
def order(source):
    pw,nu,eta,A,q0=source
    p,q,f,x,y,r,L,M,Z,g=pw
    return (g,p-A,q,f)
@lru_cache(None)
def shape(j,g,p,q,f):
    k,H=norm()
    J,G=angular(j,g,(p,q,f))
    if not J:return 0,None,()
    M=tuple(int(j!=t)for t in (2,1,0))+(0,0,0)
    T=[(mapx(add(M,w)),3*i,*shifted(k*u))for (w,i),u in J.items()if u]
    n=min(t[2]for t in T)
    return n,combine(H,G),[(w,i,v*multiplier(d-n))for w,i,d,v in T if d-n<8]
@lru_cache(None)
def linear(A,nu,eta):
    B,Y=simple(15,A,nu,eta+1)
    return B,[(add(mapx(w),(-1,0,0,0,0,0)),i,*shifted(u))for (w,i),u in Y.items()if u]
def table_fast(data,cut,det,scale=4):
    terms={};levels=Counter();assert cut==3
    grouped_source=defaultdict(list)
    for row in data:
        if row[-1]:grouped_source[order(row)].append(row)
    for m,(key,src)in enumerate(grouped_source.items()):
        # Factor the angular part once across all source monomials with fixed powers.
        n,H,J=shape(det,*key)
        if not J:continue
        D={}
        for pw,nu,eta,A,q0 in src:
            p,q,f,x,y,r,L,M,Z,g=pw
            ex=(y+x+Z,r,y,x,M,L)
            v,a=shifted(q0)
            B,Y=linear(A,nu,eta)
            G=combine(H,B)
            if any(n+v+u+scale<0 for _,_,u,_ in Y):
                P,V=table([(pw,nu,eta,A,q0)],cut,det,scale)
                for k,t in P.items():addterm(terms,k,t)
                levels+=V
                continue
            for w,i,u,t in Y:
                if n+v+u+scale>=8:continue
                addterm(D,(add(w,ex),i,G),a*t*multiplier(n+v+u+scale))
        E=[(w,i,G,z)for (w,i,G),z in D.items()if z.length()]
        for w,i,u in J:
            for y,l,G,z in E:
                addterm(terms,(add(w,y),i+l,G),u*z)
        if m%20==0:stamp('shape',m,len(grouped_source),key,len(J),len(E),len(terms))
    return {k:v for k,v in terms.items()if v.length()},levels

def engine(cut,j):
    return CommonEuler(j,base0(j),initial0(j))if cut==0 else Energy(j,15)
def path(cut,j,c):
    return work/f'v20rnagsp_{cut}_{j}_{c}.json.gz'
def write(path,doc):
    tmp=path.with_suffix('.new')
    with gzip.open(tmp,'wt',encoding='utf8')as f:json.dump(doc,f,separators=(',',':'))
    os.replace(tmp,path)
def read(path):
    with gzip.open(path,'rt',encoding='utf8')as f:return json.load(f)
def run(cut,j,cols=colors,force=False):
    D=None
    for c in cols:
        output=path(cut,j,c)
        if output.exists()and not force:continue
        if D is None:D=engine(cut,j)
        source=fullterms(c,cut,j)
        rows,lev=(table_fast if cut==3 else table)(source,cut,j)
        stamp('source',cut,j,c,len(source),len(rows),lev)
        sizes=[len(rows)]
        for stage in (1,2):
            rows=grouped(stage,D,rows,False);sizes.append(len(rows))
            stamp('stage',stage,len(rows))
        V=[[k,g,[str(x)for x in v.coeffs()]]for (p,k,g),v in rows.items()if v.length()]
        mn=min((v.valuation()for v in rows.values()if v.length()),default=8)
        print('min final',mn,flush=True)
        write(output,dict(cut=cut,det=j,color=c,scale=4,raw=len(source),sizes=sizes,level=min(6,6-mn),levels=lev,rows=V))
        del rows
    if D is not None:D.clear()
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--cut',type=int,nargs='+',default=[0,3])
    p.add_argument('--det',type=int,nargs='+',default=[0,1,2])
    p.add_argument('--color',nargs='+',default=colors)
    p.add_argument('--force',action='store_true')
    a=p.parse_args()
    for i in a.cut:
        for j in a.det:
            run(i,j,a.color,a.force)
            shape.cache_clear();kernel.cache_clear();angular.cache_clear();natural.cache_clear();fullterms.cache_clear()


