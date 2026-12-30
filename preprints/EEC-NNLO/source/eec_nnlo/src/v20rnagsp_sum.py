"""Exact b^(-6)...b^0 of RV NLP N=013715 E containing 7, pinches 0 and 3."""
if __name__=='__main__':
    from v20rfguard import guard
    guard(900)
from v20rnagsp_reduce import engine,write,read,path,work,results,colors,stamp
from v20hard import _private
from v20rvjet_rat import reg
from v20kq import periods
from functools import lru_cache
import sympy as s
import json
import gc

powers=range(-6,1)
@lru_cache(None)
def constants(level):
    return periods(level)
def matrix(cut,j,level,force=False):
    target=work/f'v20rnagsp_K{cut}_{j}.json.gz'
    if target.exists()and not force:
        obj=read(target)
        if obj['level']>=level:
            return [[s.sympify(q)for q in t]for t in obj['values'][:level+1]]
    D=engine(cut,j)
    Y=D.boundary()
    stamp('init',cut,j,level)
    a=_private('v20rvjet_afinal')
    a.alternating5=lambda:constants(level)
    a.boundary=lambda _: (D,Y)
    K=a.high(j,level)
    write(target,dict(level=level,values=[[str(t)for t in v]for v in K]))
    stamp('matrix',cut,j,level)
    return K

def contract(K,inputs):
    @lru_cache(None)
    def weight(i,g,h):
        return s.expand(sum(reg(g)[ell]*K[h-ell][i] for ell in range(h+1)))
    ans={}
    for c,rows in inputs.items():
        total={k:s.S.Zero for k in powers}
        for i,g,q in rows:
            for n,z in enumerate(q[:7]):
                if not z or z=='0':continue
                assert 6-n<len(K),(c,n,len(K))
                z=s.Rational(str(z))
                for h in range(7-n):
                    total[n+h-6]+=z*weight(i,tuple(g),h)
        ans[c]={k:s.expand(v) for k,v in total.items()}
    return ans
def accumulate(parts):
    return {c:{k:s.expand(sum(t[c][k]for t in parts))for k in powers}for c in colors}
def encode(a):
    return [[c,0,0,k,str(a[c][k])] for c in colors for k in powers]
def solve(cut,j,force=False):
    docs=[read(path(cut,j,c))for c in colors]
    assert all(d['scale']==4 and d['det']==j and d['cut']==cut and d['color']==c for c,d in zip(colors,docs))
    level=max(d['level']for d in docs)
    K=matrix(cut,j,level,force)
    ans=contract(K,{d['color']:d['rows']for d in docs})
    out=[{k:v for k,v in d.items()if k not in ('rows','levels')}for d in docs]
    stamp('contract',cut,j,level)
    return ans,out
def main(force=False):
    parts={};stat=[]
    for cut in (0,3):
        for j in range(3):
            parts[cut,j],info=solve(cut,j,force)
            stat.extend(info)
            gc.collect()
    subtotals={i:accumulate([parts[i,j]for j in range(3)])for i in (0,3)}
    full=accumulate(list(subtotals.values()))
    for c,row in full.items():
        assert not any(v.free_symbols for v in row.values())
        print(c,row,flush=True)
    doc=dict(terms=encode(full),by_pinch={str(i):encode(t)for i,t in subtotals.items()},
             by_detector={f'{i}_{j}':encode(t)for (i,j),t in parts.items()},
             source_counts=stat,source='v20rmv_cut.fullterms',normalization='a^3 dz, Born, z^(3b) stripped, no factor 16',detectors=['12','02','01'])
    dst=results/'v20rnagsp_sum.json'
    dst.write_text(json.dumps(doc,indent=1)+'\n',encoding='utf8')
    stamp('total',dst)
if __name__=='__main__':
    import sys
    main('--force'in sys.argv)

