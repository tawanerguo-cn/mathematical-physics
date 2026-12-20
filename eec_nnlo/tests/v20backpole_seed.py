"""Cross-check double tangential constants against unfurled finite-angle t periods.

Move on e=s^m, r=s from the seed to an interior point. The endpoint calculation
uses only the one-parameter restriction of the dlog connection. The comparison
evaluation solves the original t system from its t=1 Gauss boundary.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20backpole_anchor import matrix,seed,parse,RES,SEEDFILE,MATFILE
from v20fourw_period import half,start as t_start,evalk,get,Jet,psum
from flint import arb as R,arb_poly as P,ctx,arb_series,fmpq as Q
from functools import lru_cache
from collections import defaultdict
from hashlib import sha256
from itertools import product
import json,time,sys
def path(tag,rev):
    s=P([0,1])
    num,den,z={'B':(1-s,P([1]),1-s**3),'L':(P([1]),1+s,1-s**4),
               'H':(s*(1-s),1+s*(1-s),1-s**2)}[tag]
    if rev:num,den=den-num,den-z*num
    return num,den,z
def logder(a):
    if a.degree()==0:return P()
    j=next(i for i,q in enumerate(a.coeffs())if q!=0)
    p=arb_series(a.coeffs()[j:])
    return P([R(j)]+(p.derivative()/p).coeffs())
def solve(tag,rev,j,s,n):
    ctx.cap=n+1
    num,den,z=path(tag,rev)
    @lru_cache(None)
    def link(a):
        f=parse(a).num
        degree=int(f.degrees()[1])
        h=sum((num**p[1]*den**(degree-p[1])*z**p[2]*R(q) for p,q in f.terms()),P())
        return logder(h)-degree*logder(den)
    A=defaultdict(list)
    for i,l,u,q in matrix(j):A[l,u].append((i,R(q)))
    Z2,Z3,L=R(2).zeta(),R(3).zeta(),R(2).log()
    gamma={0:1,1:Z2,2:Z3,6:Z2*L,10:L,11:L**2,12:L**3}
    b=[[R(0)for _ in range(260)]for _ in range(4)]
    for (r,i,m),q in seed(tag,j,rev).items():b[r][i]+=q*gamma[m]
    ln=s.log()
    t=[[[P([v])for v in b[0]]]]
    for r in range(1,4):
        blocks=[[P()for _ in range(260)]for _ in range(r+1)]
        for a in range(r-1,-1,-1):
            tmp=[P()for _ in range(260)]
            for (l,u),edges in A.items():
                p=t[r-1][a][l]
                if p==0:continue
                v=(p*link(u)).truncate(n+1)
                for i,q in edges:tmp[i]+=q*v
            for i,f in enumerate(tmp):
                blocks[a+1][i]+=f[0]/(a+1)
                p=P((f-(a+1)*blocks[a+1][i]).coeffs()[1:]).integral()
                blocks[a][i]=p
        for i,q in enumerate(b[r]):blocks[0][i]+=q
        t.append(blocks)
    vals=[[sum((V[i](s)*ln**k for k,V in enumerate(row)),R(0))for row in t]for i in range(260)]
    return z(s),num(s)/den(s),vals
def regular(D,roots,order,n,step,initial=None,target=None):
    ctx.cap=n
    a=[Jet([step])/Jet([R(1)/2-x,step])for x in roots]
    M=[(i,l,D['letters'].index(s),R(Q(q)))for i,l,s,q in D['angular']]
    P=[[R(0)]*(26*len(a))for _ in range(order+1)]
    init=[];final=[]
    f=[Jet([]) for _ in range(26)]
    for r in range(order+1):
        v=[x-psum(y)for x,y in zip(target[r],f)]if target is not None else initial[r]
        init.append(v);f=[x+y for x,y in zip(f,v)]
        final.append([psum(x)for x in f])
        if r==order:break
        T=[[ (q*y).integral()for y in f]for q in a]
        P[r+1]=[psum(h)for row in T for h in row]
        f=[Jet([])for _ in range(26)]
        for i,l,k,q in M:f[i]+=q*T[k][l]
    return P,init,final
def periods(j,z,k,order,n):
    # t=x/(lambda+(1-lambda)*x), lambda chosen to balance both convergence disks.
    old=get(j)
    roots=[evalk(a,k,z) for a in old['letters']]
    rho=min(abs(x-1)for x in roots if not (x-1).is_zero())
    lam=(rho/(1+rho)).sqrt()
    new=[x*lam/(1-x+lam*x)for x in roots]+[-lam/(1-lam)]
    e='mobius-pole'
    D=dict(old,letters=old['letters']+[e],angular=list(old['angular']))
    for i,l,a,q in old['angular']:D['angular'].append((i,l,e,str(-Q(q))))
    C=t_start(j,z,k,order)
    bx=Jet([0,lam.log()])
    src=C[:]
    for h in range(1,order+1):
        dst=[Jet([])for _ in src]
        for i,l,a,q in D['angular']:
            if a=='1':dst[i]+=R(Q(q))*src[l]*bx/h
        src=dst;C=[x+y for x,y in zip(C,src)]
    m=lam/(1-lam)
    scale=m/(1+2*m)
    U,M=half(D,new,order,n,1,scale,constants=C)
    right,mid,_=regular(D,new,order,n,R(1)/2-scale,target=M)
    left,_,F=regular(D,new,order,n,scale-R(1)/2,initial=mid)
    V,_=half(D,new,order,n,0,scale,target=F)
    ctx.cap=order+1
    W=[Jet(list(v))-Jet(list(u))+Jet(list(r))-Jet(list(l))for u,v,l,r in zip(zip(*U),zip(*V),zip(*left),zip(*right))]
    return [w-W[260+i%26]for i,w in enumerate(W[:260])]
def check(tag,rev,j,n=92,nt=185):
    start=time.monotonic()
    s=R(1)/4
    z,k,a=solve(tag,rev,j,s,n)
    p=periods(j,z,k,order=3,n=nt)
    e=[max(abs(p[i][r]-a[i][r]).upper() for i in range(260))for r in range(4)]
    time0=round(time.monotonic()-start,3)
    print(tag,rev,j,[float(x)for x in e],time0,usage(),flush=True)
    return dict(tag=tag,rev=rev,j=j,error=[float(x)for x in e],seconds=time0)
def run():
    with ctx.workdps(43):
        if len(sys.argv)>1:return check(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
        table=[]
        for x in product('BLH',(0,1),(0,1,5)):
            q=check(*x)
            table.append(q)
            assert max(q['error'])<1e-12,q
        d=dict(scope='Numerical cross-check. All 260 t-periods, b^0..3, both orientations, each sector. Finite Taylor truncation, no interval claim for the tail.',
               s='1/4',terms_s=92,terms_t=185,sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (SEEDFILE,MATFILE)},rows=table)
        (RES/'v20backpole_seed_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

