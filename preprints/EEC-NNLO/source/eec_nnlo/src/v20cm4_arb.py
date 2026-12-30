"""Recompute extreme cells with interval arithmetic on the original scalar functions.
The quadrature array is unchanged. Only the hard call is exchanged.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_run import *
from v20virt_az import formula,chart as az_chart,letters,pairs
from v20vvrest_fast import table
from types import FunctionType
from flint import arb,ctx,fmpq
from math import prod
from functools import lru_cache

@lru_cache(None)
def instructions():
    data,labels=table()
    a,b,c,d=(x.tolist() for x in data)
    grouped=[]
    ii=0
    for coeff,k in b:
        grouped.append((coeff,d[ii:k]))
        ii=k
    ii=0
    cells=[]
    for j,col,k in c:
        cells.append((j,col,grouped[ii:k]))
        ii=k
    return a,list(map(tuple,labels)),cells

def form(values,sector):
    def scalar(t):
        if isinstance(t,Node):return t.q
        return t if isinstance(t,arb)else arb(t)
    class Node:
        def __init__(self,q=0):self.q=scalar(q)
        def degree(self):return 0
        def __neg__(self):return Node(-self.q)
        def __add__(self,t):return Node(self.q+scalar(t))
        __radd__=__add__
        def __sub__(self,t):return Node(self.q-scalar(t))
        def __rsub__(self,t):return Node(scalar(t)-self.q)
        def __mul__(self,t):return Node(self.q*scalar(t))
        __rmul__=__mul__
        def __truediv__(self,t):return Node(self.q/scalar(t))
        def __rtruediv__(self,t):return Node(scalar(t)/self.q)
        def __pow__(self,k):return Node(self.q**k)
    D={k:Node(x)for k,x in zip(letters,values)}
    @lru_cache(None)
    def marker(tag,*args):
        if tag=='L':return Node(D[args[0]].q.log())
        if tag=='D':return Node((1-D[args[0]].q/D[args[1]].q).polylog(2))
        if tag=='z2':return Node(arb(2).zeta())
        assert tag=='i3m'
        A=D[sector].q
        C=D[''.join(sorted(set('1234')-set(sector)))].q
        g=((1-A-C)**2-4*A*C).sqrt()
        x=(1+A-C+g)/2
        y=A/x
        return Node(-(2*(x.polylog(2)-y.polylog(2))+A.log()*((1-x)/(1-y)).log())/g)
    env={**formula.__globals__,'Line':Node,'Q':fmpq,'marker':marker}
    return FunctionType(formula.__code__,env)(D)

def high(s):
    # Enforce s_1234=1 before evaluating every form-factor identity.
    s=list(map(arb,map(float,s)))
    Z=sum(s)
    s=[u/Z for u in s]
    vals=[sum(v for v,e in zip(s,pairs) if set(e)<=set(k)) for k in letters]
    vals[-1]=arb(1)
    seq,labels,cells=instructions()
    call={c:form(vals,c)for c in ('12','13','14')}
    func=[call[az_chart(q)](*q).q for q in labels]
    mon=[arb(1)]
    for q in vals[:-1]:mon.extend([q,1/q])
    for i,j in seq:mon.append(mon[i]*mon[j])
    out=[arb(0)]*6
    for k,c,pieces in cells:
        v=sum(q*sum(mon[i]for i in grp) for q,grp in pieces)
        out[c]+=func[k]*v
    a,b,c,d,e,f=out
    return tuple(t/9216 for t in (4*a,2*b-4*a,c-b+a,2*d,e-d,f))

def ref(s):
    for digits in [76,115,176]:
        with ctx.workdps(digits):
            y=high(s)
            if all(t.is_finite()and t.rad()<arb('1e-15')*(1+abs(t.mid())) for t in y):
                return np.array([float(t.mid())for t in y]),digits
    raise ArithmeticError(s)

def update(d,k):
    m=d['m'];key=tuple(d['cells'][k]['key'])
    U,W=grid(key,d['n'],m,d['exps'])
    S,w,jac=geom(key,U)
    L=risk(S)
    extreme=L<1.e-15
    # Include all azimuths of a low-risk radial point, plus a shallower
    # control shell in every chart with a detected loss of precision.
    b=L.reshape(-1,m).min(1)
    shell=(b<1.5e-14)&(b>=1.e-15)
    sel=(b<1.e-15)
    if key[0]==0 and key[1] in (1,2,3,4):sel|=shell
    elif shell.any():sel[np.argmin(np.where(shell,b,np.inf))]=True
    idx=np.repeat(sel,m)
    ids=np.flatnonzero(idx)
    r=dict(key=key,replacements=len(ids),worst=float(L.min()))
    if not len(ids):return r
    assert max(L[idx])<2.e-10
    raw=kernel(True)(S[idx])
    t=time.perf_counter()
    v,digits=zip(*(ref(s)for s in S[idx]),strict=True)
    x=(w[idx]*W[idx])[:,None]*(v-raw)
    ct=body(key,[z[idx]for z in U])[2]
    old=((w[idx,None]*raw+ct)*W[idx,None]).reshape(-1,m,6).sum(1)
    new=old+x.reshape(-1,m,6).sum(1)
    diffabs=abs(new)-abs(old)
    r.update(seconds=time.perf_counter()-t,digits=max(digits),delta=x.sum(0).tolist(),
      sumabs=abs(x).sum(0).tolist(),control_sumabs=abs(x[~extreme[idx]]).sum(0).tolist(),
      replacement_peak=abs(new).max(0).tolist(),
      low_abs_delta=[diffabs[z[idx][::m]==min(z)].sum(0).tolist() for z in U[:4]],
      positions=ids.tolist(),deltas=x.tolist(),
      low_delta=[x[z[idx]==min(z)].sum(0).tolist() for z in U[:4]])
    return r

def run_high(stem):
    d=json.loads((DEST/f'v20cm4_body_{stem}.json').read_text(encoding='utf8'))
    path=DEST/f'v20cm4_arb_{stem}.json'
    out=dict(source=stem,cells=[])
    if path.exists():out=json.loads(path.read_text(encoding='utf8'))
    for k in range(len(out['cells']),len(d['cells'])):
        r=update(d,k)
        print(stem,k,r['replacements'],round(r.get('seconds',0.),2),np.round(r.get('delta',0.),7),flush=True)
        out['cells'].append(r)
        save(path,out)
    if 'total' in d:
        delta=np.sum([v.get('delta',[0.]*6) for v in out['cells']],axis=0)
        out.update(delta=delta.tolist(),total=(np.array(d['total'])+delta).tolist(),
                   check=np.sum([v.get('control_sumabs',[0.]*6)for v in out['cells']],axis=0).tolist())
    save(path,out)

def pilot():
    x=np.array([[.14,.19,.18,.21,.12,.16],[.1,.2,.15,.25,.12,.18]])
    t=time.perf_counter()
    a=kernel(True)(x)
    b=np.array([ref(s)[0]for s in x])
    print(a,b,time.perf_counter()-t,flush=True)
    assert np.max(abs(a-b)/(1+abs(b)))<1.e-11

if __name__=='__main__':
    pilot()
    for stem in sys.argv[1:]:run_high(stem)

