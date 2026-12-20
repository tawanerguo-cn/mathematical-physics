"""One-core checkpoint driver. Keeps the native open-angle input separate."""
from v20rfseven import *
import gc
def destination(N):
    return results/('v20rfseven_native_'+str(N)+'.json')
def stored(N):
    f=destination(N)
    return json.loads(f.read_text(encoding='utf8'))['values'] if f.exists()else {}
def commit(V,N):
    p=destination(N);tmp=p.with_suffix('.part')
    t=dict(N=N,scope='Native I=7/15 and 7/15/15 only, K normalization in b. Subtotal unless validated by v20rfseven_sum.',
           count=sum(sum(t['counts'].values())for t in V.values()),values=V)
    tmp.write_text(json.dumps(t,indent=1,default=str)+'\n',encoding='utf8')
    tmp.replace(p)
def expected(name,c):
    T=json.loads((results/'v20jseven_rows.json').read_text(encoding='utf8'))['rows']
    rows=[r for r in T if r['color']==c and tag(r['edges'],sorted(set(r['J'])))==name]
    assert rows
    return {j:sy.expand(sum(sy.sympify(t['b'].get(str(j),'0'))for t in rows))for j in range(-7,1)}
def accept(name,c,nums,N,V,method,out,**kwargs):
    Z={j:sy.expand(t)for j,t in V.items()if j<=0 and t}
    if N==0 and c<3:
        ref=expected(name,c)
        assert all(not sy.expand(ref[j]-Z.get(j,0))for j in ref),(name,c,[sy.expand(ref[j]-Z.get(j,0))for j in ref])
    out[name+'.'+str(c)]=dict(name=name,color=c,counts=dict(nums),method=method,b=Z,**kwargs)
    commit(out,N)

def direct(name,N,out,which=None,verbose=False):
    q=manifest(N)['groups'][name]
    p=tuple(q['p']);K=tuple(q['K'])
    nums,U=data(name,N)
    kind='fraction'if 4 in p and len(p)==2 else 'star'
    R=Chart(p,K,kind)
    engine=Solver(use_left=True)
    for c,X in sorted(U.items(),key=lambda t:len(t[1])):
        if name+'.'+str(c)in out or (which is not None and c not in which):continue
        t0=time.time()
        T=R.expression(X)
        D,E,var=R.lean(T)
        V=paths(D,var)
        if not V:print('no path',name,c,flush=True);continue
        last,order,cost=V[0]
        a=check(D,E,order)
        if a['bad']:print('face',name,c,order,a['bad'],flush=True);continue
        try:
            z=engine.integral(D,E,order,-1,verbose)
        except (ValueError,AssertionError,ArithmeticError,IndexError,OverflowError,NotImplementedError)as exc:
            print('exception',name,c,type(exc).__name__,str(exc)[:200],flush=True)
            continue
        z={j-1:v for j,v in z.items()}
        accept(name,c,nums[c],N,z,kind,out,order=order,audit=a)
        print('ok',name,c,len(E),min((j for j,u in z.items()if u),default=99),round(time.time()-t0,1),flush=True)

def run(N,names=None,which=None,verbose=False):
    M=manifest(N)['groups']
    if not names:names=sorted((g for g,r in M.items()if not r['cycle']),key=lambda a:(len(M[a]['p']),4 in M[a]['p'],len(M[a]['K']),M[a]['count']))
    out=stored(N)
    for name in names:
        if all(name+'.'+str(c) in out for c in M[name]['by_color']):continue
        direct(name,N,out,which,verbose)
        gc.collect()
if __name__=='__main__':
    N=int(sys.argv[1]);names=[v for v in sys.argv[2:]if not v.startswith('--')]
    run(N,names,[0,1,2]if not N else None,'--verbose'in sys.argv)

