"""Collect exact Gaussian pieces for the 12 double rapidity face."""
from v20backgap12_recast import *
from functools import lru_cache
import sympy as sy
import numpy as np
import hashlib
powers=tuple(range(-4,1))
raw=lambda name:(results/f'{name}.json').read_bytes()
@cache
def get(path):
    return json.loads(raw(path))
@cache
def expr(txt):
    v=sy.sympify(txt)
    assert not v.has(sy.Float)
    return v
def pack(t):
    return sy.Matrix([[expr(t[c][str(i)])for i in powers]for c in colors])
def dual(t):
    return sy.Matrix([[expr(x)for x in t[str(c)]]for c in range(7)])
def pretty(t):
    return {c:{str(j):str(sy.expand(t[i,j+4]))for j in powers}for i,c in enumerate(colors)}
def mats(t):
    return np.array(t.evalf(),dtype=float)
def getany(lst):
    return next((name for name in lst if (results/(name+'.json')).is_file()),None)
class Group:
    def __init__(self,k):
        self.k=k;self.pieces={};self.files={};self.missing=[]
    def add(self,group,names,mode=None):
        name=getany(names)
        if name is None:self.missing.append((group,names));return
        assert name not in self.files
        t=get(name)
        if mode=='dual':v=dual(t['totals'][str(self.k)])
        elif mode=='extra':v=sum((pack(x)for x in t.values()),sy.zeros(7,5))
        elif name.startswith('v20backdual_'):v=dual(t['totals'])
        else:v=pack(t)
        self.files[name]={'group':group,'sha256':hashlib.sha256(raw(name)).hexdigest()}
        self.pieces[name]=v
    def subtotal(self,group=None):
        return sum((v for n,v in self.pieces.items()if group is None or self.files[n]['group']==group),sy.zeros(7,5))

    def solve(self):
        k=self.k
        self.add('central2and3',['v20backdual'],'dual')
        for d in (5,6):
            for kind in ('zero','flip'):
                if not (d==6 and k==2 and kind=='flip'):
                    self.add('mirror',[f'v20backrrone_{kind}_{k}_{d}'],'extra')
        families0=get(f'v20backgap12_mix_{k}_3_18_26')
        for n in sorted(families0):
            stem=n.removeprefix('m_')
            if stem.count('_')>=3:continue
            mid='m_' if n!=stem else ''
            self.add('primary4',[f'v20backdual_{mid}{k}_{stem}',f'v20backrrone_d4_{k}_{n}',f'v20backgap12_extra_{k}_{n}'])
        self.add('second',[f'v20backrrone_second_{k}'],'extra')
        for fs,rows in sorted(regroup(new(k)).items()):
            label=tag(fs)
            self.add('second',[f'v20backdual_s_{k}_{label}',f'v20backgap12_final_{k}_{label}'])
        return self
    def check(self):
        t=self.subtotal()
        k=self.k
        ref=sy.Matrix([0,0,sy.Rational(3,2),0,0,0,0]if k==3 else [-3,sy.Rational(-3,4),sy.Rational(15,4),0,0,0,0])
        assert t[:,0]==ref,t[:,0]-ref
        assert t[5,:]==sy.zeros(1,5)
        if k==3:assert t[:2,:]==sy.zeros(2,5)and t[6,:]==sy.zeros(1,5)
        q=get(f'v20backgap12_mix_{k}_3_18_26')
        tests={}
        for group in ('primary4','second'):
            idx=[n for n in q if (n.removeprefix('m_').count('_')>=3)==(group=='second')]

            values=np.array([q[n]['values']for n in idx])
            target=mats(self.subtotal(group))[:,:2]
            residual=abs(values.sum(0)[-1,:,-2:]-target)
            discrepancy=abs(values[:,0,:,-2:]-values[:,-1,:,-2:]).sum(0)
            tests[group]={'families':len(idx),'abs_residual':residual.tolist(),'grid_change_sum':discrepancy.tolist()}
        return tests
def main(orders):
    dst={'definition':'12, FP_eta, detector and spectator average, exp(-2 EulerGamma b), no outside Gamma or Jacobian','table':{},'sources':{},'parts':{},'checks':{}}
    for k in orders:
        a=Group(k).solve()
        print(k,len(a.files),'missing',[p[1][0]for p in a.missing],flush=True)
        print('subtotal' if a.missing else 'total',pretty(a.subtotal()),flush=True)
        if not a.missing:
            dst['table'][k]=pretty(a.subtotal())
            dst['checks'][k]=a.check()
            dst['sources'][k]=a.files
            dst['parts'][k]={n:pretty(a.subtotal(n))for n in sorted({v['group']for v in a.files.values()})}
    if len(dst['table'])==len(orders):
        suff='' if len(orders)==2 else f'_{orders[0]}'
        (results/f'v20backgap12{suff}.json').write_text(json.dumps(dst,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    install(838)
    main(list(map(int,sys.argv[1:]))or[3,2])
