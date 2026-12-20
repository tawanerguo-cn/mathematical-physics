"""Polynomial integration of alpha1/(alpha1+alpha2). Keep the two branches on the same contour."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfpent65 import *
from v20rfpent65_ratio import factor
from v20rfpent65_push import fixed
from v20rayform import Set,plus,times,Mat
from v20r00_chart import facts,fkey,order,ring
from v20rvjet_rat import Series
from v20jetdbl_general import reduce_words
from v20rayaudit import audit
from math import comb
from functools import lru_cache
def charts(w):
    f,t,p,r,d,u=ring().gens()[:6]
    A=1+f;B=1+t;C=1+p
    W=pin.Pack((0,5,7,15),(),1,7);X=W.X
    # r=alpha0, d=alpha2, u=alpha3 before the changes of variables.
    cols=[X.lookup[fkey(k)]for k in (r,d,u,1+r+d+u,r*f*t*p+r*d*t*p*A+r*u*A*B*C+u*p)]
    H=1+r*(1+t*u)
    Delta=p*r*t*(u-1)
    F0=r*t*A*(p+r*u*B*C)
    F1=r*t*(p*(f+u)+A*r*u*B*C)
    assert F1-F0==Delta
    F=F1 if w else F0
    D=Counter({k:int(W.D[k][0,0])for i,k in enumerate(X.keys)if i not in cols})
    for g,h in ((H,-2),(F,1),(Delta,0),(u,0)):
        for k,y in facts(g):D[k]+=h*y
    D={k:Mat([[v]])for k,v in D.items()}
    Y=Set(D)
    def unit(x):
        q,z=Y.product([(x,1)])
        assert q==1
        return z
    proot,pden,pH,pr,pe=map(unit,[F,Delta,H,r,r*t*u])
    jac=unit(r*t)
    links=[(i,Y.lookup[k])for i,k in enumerate(X.keys)if i not in cols]
    @lru_cache(None)
    def endpoint(m,n,a):
        out=[]
        for j in range((n if w else m)+1):
            k=(m if w else n)+j
            c=comb(n if w else m,j)*(-1)**(j if w else n+1)
            out.append((plus(times(proot,k+1-a),times(pden,-1-k)),factor(a,k)*c))
        return out
    def project(T):
        out={}
        for z,M in T.items():
            v,m,e,h,g=(z[i]for i in cols)
            a=-g
            n=2*a-4-h-e-m-v
            assert m>=0 and n>=0
            x=list(jac)
            for i,j in links:x[j]+=z[i]
            x=plus(x,plus(times(pH,h),plus(times(pr,v),times(pe,e))))
            q=Series(M.entries(),prec=8)
            for y,w in endpoint(m,n,a):
                D=plus(x,y)
                out[D]=out[D]+w*q if D in out else w*q
        return {k:Mat(8,1,[z[i]for i in range(8)])for k,z in out.items()if z.length()}
    axes=(2,0,3,1,5)
    return D,project,axes
def combine(values):
    T=defaultdict(Q);Z=hard.mzv(7)
    for rows in values:
        for j,u,z,v in rows:T[7+j,tuple(u),z]+=Q(v)
    report={}
    raw=reduce_words({k:v for k,v in T.items()if v},(0,1,-1),Z,7,show=True,check=True,details=report)
    P=hard.pref(7)
    ans={}
    for j in range(8):
        y=s.expand(sum(P[j-k]*raw[k]for k in range(j+1)))
        if y:ans[str(j-7)]=str(y)
    return ans,report
def evaluate(T,base,plan=False):
    values=[];profiles=[]
    for w in (0,1):
        D,pr,axes=charts(w)
        path=root/f'{base}_cut{w}.json'
        if not path.exists():
            A=pr(T)
            rays=audit(D,A,list(axes),False)
            bad=[r for r in rays if not r[1]and r[2]<=0]
            assert not bad,bad
            status('joined',w,len(A),len(rays),axes)
            if plan:continue
            val,p=fixed(D,A,axes,str(path.with_suffix('')),unjoined=True)
            save(path,[val,p])
            del D,A;cacheclear();gc.collect()
        val,p=read(path)
        values.append(val);profiles.append(p)
    if plan:return
    ans,report=combine(values)
    return ans,dict(cut=profiles,report=report)
def main(c,n,plan=False):
    M=restore(tile(c,n,1))
    out=evaluate(M,f'{c}_{n}',plan)
    if plan:return
    ans,P=out
    if checkpt(c,n,1).exists():
        ref,_=read(checkpt(c,n,1))
        assert not any(s.expand(s.sympify(ans.get(i,'0'))-s.sympify(ref.get(i,'0')))for i in set(ans)|set(ref)),(ans,ref)
        status('joined check',c,n)
    else:save(checkpt(c,n,1),[ans,P])
if __name__=='__main__':
    os.environ['RMV_PROJECT']='1'
    for case in sys.argv[1:]:
        if case!='plan':main(*map(int,case.split(',')),plan='plan'in sys.argv)

