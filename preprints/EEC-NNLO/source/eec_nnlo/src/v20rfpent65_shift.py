"""Subtract the measured leading color ratios before Taylor expansion. Reinsert them exactly at n=0."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfpent65 import *
from v20rfpent65_pack import compact
from v20rfpent65_push import fixed
from v20rfpent65_ratio import test
scales={1:Q(-3,2),2:Q(1,2)}
def shifted(c):
    T=raw(c,0)
    r=scales[c]
    for (j,P,V,a),q in raw(0,0).items():
        k=(c,P,V,a)
        T[k]=T.get(k,Poly())-q*r
    return {k:q for k,q in T.items()if q}
def loc(c,j):return root/f'shift_{c}_{j}.gz'
def prepare(c):
    if all(loc(c,j).exists()for j in range(4)):return
    T=shifted(c)
    status('shift',c,scales[c],len(T))
    P=pin.parent(NN,T,0)
    del T;gc.collect()
    D=pin.reduce0(NN,P)
    del P;gc.collect()
    for j,(_,_,pivot,axes)in plans().items():
        V={k:D.pop(k)for k in list(D)if k[0]==j}
        if loc(c,j).exists():continue
        Y,U=compact(NN,EE,j,V,pivot)
        status('residual tile',c,j,len(U))
        assert U
        store(loc(c,j),U)
        del V,Y,U;gc.collect()
def reinstate(c,j,M):
    assert checkpt(0,0,j).exists()
    ref=restore(tile(0,0,j))
    r=scales[c]
    for k,w in ref.items():
        if k in M:M[k]+=w*r
        else:M[k]=w*r
    M={k:v for k,v in M.items()if v}
    store(tile(c,0,j),M)
def branch(c,j):
    assert checkpt(0,0,j).exists()
    if checkpt(c,0,j).exists():return
    M=restore(loc(c,j))
    ref,_=read(checkpt(0,0,j))
    tot=defaultdict(int)
    for k,q in ref.items():tot[int(k)]+=s.sympify(str(scales[c]))*s.sympify(q)
    profile=[]
    if j in (0,2):
        from v20rfpent65_beta import evaluate
        val,p=evaluate(c,0,j,use=M)
    elif j==1:
        from v20rfpent65_cut import evaluate
        val,p=evaluate(M,f'shift_{c}')
    if j!=3:
        for h,z in val.items():tot[int(h)]+=s.sympify(z)
        profile.append(p)
    for w in ((0,1)if j==3 else ()):
        base=root/f'shift_{c}_{j}_w{w}'
        f=base.with_suffix('.json')
        if not f.exists():
            D,B,order=test(M,w)
            status('residual',c,j,w,len(B))
            val,p=fixed(D,B,order,str(base))
            save(f,[val,p]);del D,B;gc.collect()
        val,p=read(f)
        for h,z in val.items():tot[int(h)]+=s.sympify(z)
        profile.append(p)
        cacheclear();gc.collect()
    reinstate(c,j,M)
    out={str(k):str(e)for k,v in tot.items()if(e:=s.expand(v))}
    save(checkpt(c,0,j),[out,dict(scale=str(scales[c]),reference=0,shifted=profile)])
    status('done',c,0,j,out)
if __name__=='__main__':
    os.environ.update(RMV_PROJECT='1',RMV_HORNER='1',RMV_FOLD='0')
    for q in sys.argv[1:]:
        c=int(q[-1])
        prepare(c)
        if q.startswith('pack'):continue
        for j in (0,2,3,1):branch(c,j)
    total()

