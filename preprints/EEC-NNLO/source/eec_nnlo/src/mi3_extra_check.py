"""Unprojected deterministic D=8 validation of labelled 12,13,15 phase-space cuts."""
from mi3_extra import *
from mi3_direct import denoms,vectors,xgrid,grid,direct, np

@lru_cache(None)
def setup(D):
    rows=load()
    coeff={}
    invperm={}
    for case,(order,names) in cases.items():
        perm=[PAIRS.index(tuple(sorted([order.index(str(i+1)),order.index(str(j+1))]))) for i,j in PAIRS]
        invperm[case]=perm
        for a,b in combinations_with_replacement(names,2):
            key=a+'_'+b
            P=defaultdict(float)
            for n,row,t in rows[key]:
                P[tuple(sorted(perm[k] for k in row))]+=t*D**n
            coeff[case+'_'+key]=P
    mons=sorted(set(t for c in coeff.values() for t,v in c.items() if v))
    M=np.array([[v.get(k,0.) for k in mons] for v in coeff.values()])
    return list(coeff),M,np.array(mons),invperm
def extra(S,D):
    names,M,mons,perm=setup(D)
    a,b,c,d=mons.T
    nums=M@(S[a]*S[b]*S[c]*S[d])
    f={tag:denoms(S[p]) for tag,p in perm.items()}
    den=np.array([f[case][n]*f[case][m] for case,n,m in (k.split('_') for k in names)])
    return nums/den

def evaluate_both(z,n=16,D=8):
    b=(D-2)//2
    u,w=grid(n)
    c,wc=grid(3,b-.5,b-.5)
    x=xgrid(z,D)
    parts=[x,(u,w),(np.r_[u,1+u],np.r_[w,w]),grid(6,b-2,2*b-4),
           (2*c-1,wc/wc.sum()),grid(5,b-2,b-2),(2*np.pi*np.arange(3)/3,np.full(3,1/3))]
    dim=[len(a) for a,b in parts]
    keys=list(load())+setup(D)[0]
    sums=np.zeros(len(keys))
    total=np.prod(dim)
    for j in range(0,total,2000):
        ix=np.unravel_index(np.arange(j,min(j+2000,total)),dim)
        t=[a[k] for (a,b),k in zip(parts,ix)]
        weights=np.prod([b[k] for (a,b),k in zip(parts,ix)],axis=0)
        S,f=vectors(t,z,D)
        sums+=np.concatenate([direct(S,D),extra(S,D)])@(f*weights)
    return dict(zip(keys,sums))

def merged():
    dic=dict(mi3_eval.tab()['pairs'])
    dic.update(json.loads(RED.read_text())['pairs'])
    return dict(pairs=dic)

def check(d,z):
    test=evaluate_both(float(z))
    ref=exact(-2,z,'pairs',table=d)
    group=lambda k:k[:2] if k[:2] in ('PP','PS') else 'PG'
    maxes={tag:max(abs(v) for k,v in ref.items() if group(k)==tag) for tag in ('PP','PS','PG')}
    diff={k:float(abs(test[k]-v)) for k,v in ref.items()}
    err={k:float(diff[k]/max(abs(v),mp.mpf('1e-5')*maxes[group(k)])) for k,v in ref.items()}
    print(z,len(test),max(err,key=err.get),max(err.values()),max(diff.values()),flush=True)
    assert max(err.values())<1e-10
    return dict(D=8,z=z,quad=test,ref={k:mp.nstr(v,25) for k,v in ref.items()},scaled_error=err,absolute_error=diff)
if __name__=='__main__':
    mp.mp.dps=40
    v=[]
    d=merged()
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        v.append(check(d,z))
        (ROOT/'results/mi3_extra_check.json').write_text(json.dumps(v,indent=1,allow_nan=False)+'\n')
