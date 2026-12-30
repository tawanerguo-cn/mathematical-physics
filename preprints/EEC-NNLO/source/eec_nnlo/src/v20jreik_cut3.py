"""Pinch 3 of N=013715. Excludes any unintegrated primitive remainders."""
from v20jreik_run import encode,decode,save_json
from v20jreik_solve import *
from v20rvjet_ibp import addterm
import v20jpent_full as full
import v20jpent_tri as tri

@lru_cache(None)
def kernel(j,g,ns,A,nu,eta):
    n,H=norm()
    Z,P=simple(15,A,nu,eta+1)
    Y,G=angular(j,g,ns)
    M=tuple(int(j!=d)for d in (2,1,0))+(0,0,0)
    h=combine(H,Z,G)
    terms={}
    for (u,i),w in Y.items():
        for (a,k),v in P.items():
            put(terms,(mapx(add(M,add(u,a))),3*i+k,h),w*v*n)
    return [(p,i,h,cv(v))for (p,i,h),v in terms.items()if v]

def sources(key,j):
    color,E=key
    if color=='FAf':
        for pw,nu,eta,val in tri.terms(E,3,j):
            p,q,f,x,y,r,V,g=pw
            yield (p,q,f,x,y,r,V,0,0,g),nu,eta,1-eta+g,val
    else:yield from full.fullterms(color,E,3,j)

def input_table(key,j):
    data={}
    for pw,nu,eta,A,val in sources(key,j):
        p,q,f,x,y,r,V,Y,t,g=pw
        ex=(y+x+t,r,y,x,Y,V)
        c=cv(val/b**2) # b*val; the kernel contributes b^3.
        for w,i,h,v in kernel(j,g,(p-A,q,f),A,nu,eta):
            addterm(data,(add(ex,w),i,h),v*c)
    return {k:w for k,w in data.items()if w.length()}

def reduce_set(E,keys):
    data={}
    for key in keys:
        for (p,i,h),w in input_table(key,E.j).items():data[p,i,(key,h)]=w
    print('raw',E.j,len(data),flush=True)
    for stage in [1,2]:
        data=grouped(stage,E,data,False)
    out=defaultdict(dict)
    for (p,i,(key,h)),w in data.items():
        if w.length():out[key][i,h]=w
    cap=7-min(w.valuation()for t in out.values()for w in t.values())
    print('reduced',E.j,len(data),cap,flush=True)
    return out,cap

def solve_set(j):
    now=time.time()
    E=Energy(j,15)
    keys=list(full.families())
    good=[k for k in keys if all(not full.primitive(*k,m)[1]for m in range(3))]
    remainder=[k for k in keys if k not in good]
    ref=[('FAf',e)for e in (7,14)]
    terms={}
    level=0
    for chunk in [ref,good,remainder]:
        t,cap=reduce_set(E,chunk)
        terms.update(t)
        level=max(level,cap)
        print('elapsed',time.time()-now,flush=True)
    E.clear()
    K=E.periods(level)
    ans={}
    for key,t in terms.items():
        adj={}
        for (i,h),w in t.items():
            assert w.valuation()>=1
            adj[i,h]=Series(w.coeffs()[1:],prec=7)
        ans[key]=combine_row(adj,K)
    for key in ref:
        path=results/('v20jpent_%d_cut3det%d.json'%(key[1],j))
        assert merge(ans.get(key,{}))==merge(decode(json.loads(path.read_text(encoding='utf-8')))),key
    save_json('v20jreik_cut3det%d.json'%j,[[c,e,encode(ans.get((c,e),{}))]for c,e in keys])
    print('finished',j,round(time.time()-now,2),flush=True)

def join():
    tab=defaultdict(list)
    for j in range(3):
        data=json.loads((results/('v20jreik_cut3det%d.json'%j)).read_text(encoding='utf8'))
        for c,e,series in data:tab[c,tuple(e)].append(decode(series))
    assert set(tab)==set(full.families())
    assert all(len(v)==3 for v in tab.values())
    sums=[[c,e,encode(merge(*v))]for (c,e),v in sorted(tab.items())]
    save_json('v20jreik_cut3.json',sums)

if __name__=='__main__':
    for a in sys.argv[1:]or ['0','1','2','join']:
        if a=='join':join()
        else:solve_set(int(a))
