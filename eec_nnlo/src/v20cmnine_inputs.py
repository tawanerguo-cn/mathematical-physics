"""Read and independently reconcile the open-angle endpoint information."""
import os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
from pathlib import Path
from math import factorial
from hashlib import sha256
import json
import numpy as np
import sympy as sp
import v20rjoin as rj
from v20rlog import source,middle
P=Path(__file__).resolve().parents[1]
D=P/'results'
COLS=list(rj.COLORS)
WEIGHTS=list(rj.weights)
def path(key):return D/('v20'+key+'.json')
def read(key):return json.loads(path(key).read_text(encoding='utf8'))
def write(key,result):
    assert key.startswith('cmnine')
    p=path(key);q=p.with_suffix('.part')
    q.write_text(json.dumps(result,ensure_ascii=False,indent=1,allow_nan=False)+'\n',encoding='utf8')
    q.replace(p)
def eq(a,b):
    assert sp.expand(a-b)==0,(a,b)
def symbolic(q):return sp.sympify(q)
def dec(t):return float(sp.N(t,31))if t is not None else None
def pack(t):return [str(q)if q is not None else None for q in t]
def checksum(p):return sha256(p.read_bytes()).hexdigest()
def small_exact():
    # RR_m and RV_m in v20rjoin use the open DZ convention, not K.
    if path('rjoin').exists():
        a=read('rjoin')
        x={c:list(map(symbolic,a['coefficients']['0'][c]['log'])) for c in COLS}
        return x,dict(mode='complete',source=path('rjoin').name,sha=checksum(path('rjoin')))
    if path('rthree_B1').exists():
        f=path('rthree_B1')
    else:f=P/'build/v20rthree_partial_B1.json'
    if f.exists():
        r1=json.loads(f.read_text(encoding='utf8'))['RR_B1']
        stamp=checksum(f)
    else:
        # The checked partial RR table is embedded for replay without build/.
        old=read('cmnine_inputs')['method']
        assert old['source']==f.name
        r1=old['RR_B1'];stamp=old['sha']
    r3=read('rfjoin')
    assert r3['complete']and r3['records']==1841364
    V=source(0);M=middle(0)
    rv,_=rj.rv_joint()
    low=read('rlog')['coefficients']['0']
    data={}
    for c in COLS:
        def h(m,j):
            if m==2:return M.get((c,j),sp.S.Zero)
            r=r3['spectrum_b'] if m==3 else r1
            return symbolic(r[c].get(str(j),'0'))+rv.get((c,0,m,j),sp.S.Zero)
        l1=rj.single(0,c,p3=h(3,-1))
        l2=symbolic(low[c]['log2'])
        l0=None
        if c in r1:
            # Check every pole and all superfluous logarithms directly.
            v=[]
            for i in range(-7,1):
                for j in range(8+i):
                    q=sp.expand(V.get((c,i,j),sp.S.Zero)+sum(h(m,i-j)*m**j for m in (1,2,3))/factorial(j))
                    if i or j>2:eq(q,0)
                    else:v.append(q)
            l0=v[0]
            eq(v[1],l1);eq(v[2],l2)
        data[c]=[l0,l1,l2]
    return data,dict(mode='partial'if len(r1)<7 else'complete',source=f.name,sha=stamp,
                     unavailable=[c for c in COLS if c not in r1],log1='pole projection with RR+RV m=3 and m=2',RR_B1=r1)
def obtain():
    a=read('closed');h=read('hmomjoin');b=read('backsolve');nine=read('nine')
    assert nine['complete']and not nine['provisional']and nine['preference']=='matched'
    assert nine['color_order']==COLS==b['colors']
    assert list(map(symbolic,h['weights']))==list(map(symbolic,nine['weights_em']))==WEIGHTS
    assert h['sha256']['closed']==checksum(path('closed'))
    assert h['checks']==14
    q0,meta=small_exact()
    d={}
    for c in COLS:
        raw=a['colors'][c]['distribution']
        p,q=[list(map(symbolic,raw[t]))for t in ('small','back')]
        L=q0[c]
        if c=='Fff':
            for j,k in enumerate(L):eq(k,symbolic(read('nineflseries')['coefficients']['0']['log'+str(j)]))
        def back(n,j):return symbolic(b['solutions'][str(n)][str(j)]['physical'][c])
        for j in (3,4,5):eq(q[j],back(-1,j))
        G=[back(0,4),back(0,5)]
        op=[]
        for j in range(2):
            x=h['moments'][f'M{j}'][c]
            g=symbolic(x['open'])
            eq(g,symbolic(x['H3'])+symbolic(x['H45']))
            eq(g,symbolic(raw['total'])/2-symbolic(raw['v'+str(j)]))
            op.append(g)
        def plus(x):return sum((-1)**k*factorial(k)*v for k,v in enumerate(x))
        H=plus(p)-plus(q)
        m=[sp.expand(op[0]+H),sp.expand(op[1]-H)]
        eq(sum(m),symbolic(raw['mu0']));eq(m[1],symbolic(raw['mu1']))
        sing=sp.expand(6*sum((-1)**k*factorial(k)*v*(1-sp.Rational(1,2**(k+1))) for f in (p,q)for k,v in enumerate(f)))
        r=[sp.expand(L[0]-q[0])if L[0]is not None else None,L[1],L[2]]
        y=dict(p=p,q=q,open=op,m=m,small=L,regular_small=r,regular_back45=G,singular_C=[sing])
        d[c]=dict(exact={k:pack(v)for k,v in y.items()},numeric={k:list(map(dec,v))for k,v in y.items()})
        print(c,'ordinary small',d[c]['numeric']['small'],'M',d[c]['numeric']['m'],'back45',d[c]['numeric']['regular_back45'],flush=True)
    out=dict(colors=COLS,weights=list(map(str,WEIGHTS)),rows=d,method=meta,
             scope='Born dz, a=alpha_s(Q)/(2pi), stripped. open=Hadamard finite parts for (1-z),z. m=regular R moments for (1-z),z. regular_small uses log z ascending after q[0] is removed. regular_back45 uses log(1-z) powers 4,5.',
             hashes={k:checksum(path(k))for k in ['closed','hmomjoin','backsolve','nine','rfjoin','rlog','rmv_sum']})
    write('cmnine_inputs',out)
    return out
if __name__=='__main__':obtain()
