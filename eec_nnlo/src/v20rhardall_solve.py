"""All 630 RR groups in m=1. The input power p always denotes [x^p]Q, even for k>0."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rhardall import *
from v20rhardall_bound import boundfile
from flint import ctx,fmpq as Q,fmpq_series as Series
import sympy as sy
@lru_cache(None)
def book(sharp=True):
    doc=json.loads((boundfile if sharp else certificate).read_text(encoding='utf8'))
    if sharp:assert digest(certificate)==doc['base_sha256']
    for key,h in doc['inputs'].items():assert digest(results/key)==h
    return doc
def single(i,ext,rows,c,p,show=False,sharp=True):
    """Calculate one color with the entire original numerator of a denominator group."""
    ctx.cap=max(ctx.cap,20)
    meta=book(sharp)['groups'][i];ext=tuple(ext)
    assert i==meta['id'] and ext==tuple(meta['masks'])and len(rows)==meta['records']
    sel=[u for u in rows if u[0]==c]
    if not sel:raise ValueError(('missing color in group',i,c))
    k=meta['k'];n=p+k
    e=tuple(t for t in ext if t!=3)
    item=dict(id=i,c=c,color=colors[c],p=p,k=k,n=n,records=len(sel),used=sum(int(q[2][0])<=n for q in sel))
    if not item['used']:return dict(**item,branches=[],b={})
    T={};details=[];total=defaultdict(lambda:sy.S.Zero)
    for br in meta['branches']:
        g=br['gauge']
        if g not in T:
            T[g]=R3.numerator(ext,sel,n,g)if k else E.numerator(e,sel,n,g)
        if not T[g]:continue
        O=object_for(e,br)
        H,s=R3.shifted_expression(O,T[g],k) if k else O.expression(T[g])
        assert s<=br['gamma_poles_max']
        if not H:continue
        order=tuple(br['order']);cap=len(order)+s
        assert cap<=br['finite_weight_max']<=8
        cert=book(sharp)['charts'][br['chart']]
        assert [[str(E.pp(v)),int(O.D[v][0,0])]for v in sorted(O.D)]==cert['twists']
        for j in cert['zero_mass_axes']:
            w=O.K.lookup[E.fkey(E.ring().gens()[j])]
            assert min(u[w]for u in H)>=0
        Z=E.action(O.D,E.vectors(H,cap),order,E.mzv(cap),cap,show)
        if br.get('fused'):
            G=K.correction(cap)
            Z=[sum(Z[j]*G[q-j]for j in range(q+1))for q in range(cap+1)]
        for j,v in enumerate(Z):total[j-cap]+=v
        details.append(dict(chart=br['chart'],keys=len(H),gamma_poles=s,weight_cap=cap))
        del H;gc.collect()
    return dict(**item,branches=details,b={str(j):str(w)for j,v in sorted(total.items())if(w:=sy.expand(v))})
def stream(ids,p,cols=None,show=False):
    ids=sorted(set(ids))
    if not all(0<=i<630 for i in ids):raise ValueError(ids)
    for i,e,T in E.data(ids):
        choices={q[0]for q in T}
        if cols is not None:choices.intersection_update(cols)
        for col in sorted(choices):
            yield single(i,e,T,col,p,show)
        clear()
@lru_cache(None)
def common_gamma(level):
    f=[sy.S.One]
    for j in range(1,level+1):
        f.append(sy.expand(sum((f[j-h]*(-1)**h*(2*2**h-1-6**h)*sy.zeta(h)for h in range(2,j+1)),sy.S.Zero)/j))
    return f
@lru_cache(512)
def transform(n,p,level):
    """[z^(n+b)] weight of [x^p]Q. The result is Taylor-regular in b."""
    assert n>=p>=-2 and level>=0
    ctx.cap=max(ctx.cap,level+1)
    b=Series([0,1],prec=level+1);I=Series([1],prec=level+1)
    q=(1+2*b)*(2+2*b)/(2*(1+b))
    for j in range(1,p+3):q*=j+2*b
    for j in range(1,p+6):q/=j+6*b
    a=3+p+2*b;d=6+p+6*b
    m=n-p;h=I;w=[I]
    for j in range(m):w.append(w[-1]*(j-b)/(j+1))
    total=w[m]
    for j in range(m):
        h=h*(a+j)**2/((j+1)*(d+j))
        total+=h*w[m-1-j]
    y=q*total;F=common_gamma(level)
    return tuple(sy.expand(sum(F[j-r]*sy.Rational(str(y[r]))for r in range(j+1)))for j in range(level+1))
def physical(n,series):
    """Merge a dict of x^p Laurent series into the coefficient of z^(n+b)."""
    out=defaultdict(lambda:sy.S.Zero)
    for p,row in series.items():
        if not row or int(p)>n:continue
        m=max(0,-min(map(int,row)))
        W=transform(n,int(p),m)
        for i,x in row.items():
            for j in range(1-int(i)):
                out[int(i)+j]+=sy.sympify(x)*W[j]
    return {str(i):str(z)for i,v in sorted(out.items())if(z:=sy.expand(v))}
def at_z(i,c,n,show=False):
    idx,ext,T=next(E.data([i]));k=ext.count(3)
    data=[single(i,ext,T,c,p,show)for p in range(-k,n+1)]
    return dict(id=i,c=c,color=colors[c],n=n,raw=data,b=physical(n,{row['p']:row['b']for row in data}))
def full(n,ids=range(630),cols=None,at_angle=True,show=False):
    """Finite coefficient algorithm. Optional sublists preserve the original group/color indices."""
    groups=sorted(set(ids))
    if not all(0<=i<630 for i in groups):raise ValueError(groups)
    colors0=sorted(set(range(len(colors))if cols is None else cols))
    if not all(0<=i<len(colors) for i in colors0):raise ValueError(colors0)
    table=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:sy.S.Zero)))
    count=0
    for i,e,T in E.data(groups):
        for c in sorted({v[0]for v in T}.intersection(colors0)):
            count+=sum(v[0]==c for v in T)
            for p in (range(-e.count(3),n+1)if at_angle else (n,)):
                row=single(i,e,T,c,p,show)
                for j,z in row['b'].items():table[c][p][j]+=sy.sympify(z)
        clear()
    if len(groups)==630 and len(colors0)==len(colors):assert count==1128099
    raw={c:{p:{j:str(u)for j,y in row.items()if(u:=sy.expand(y))}for p,row in table[c].items()}for c in colors0}
    values={colors[c]:(physical(n,raw[c])if at_angle else raw[c].get(n,{}))for c in colors0}
    return dict(n=n,variable='z^(n+b)'if at_angle else 'x^n',records=count,groups=groups,b=values)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('group',type=int,choices=range(630))
    parser.add_argument('color',type=int)
    parser.add_argument('power',type=int)
    parser.add_argument('--z',action='store_true')
    parser.add_argument('--show',action='store_true')
    opt=parser.parse_args()
    if opt.z:result=at_z(opt.group,opt.color,opt.power,opt.show)
    else:
        i,e,rows=next(E.data([opt.group]))
        result=single(i,e,rows,opt.color,opt.power,opt.show)
    print(json.dumps(result,indent=1))
