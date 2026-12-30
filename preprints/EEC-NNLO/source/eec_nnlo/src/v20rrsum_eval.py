"""All-angle Euler projection for completed unpinched 1+4 RR families.

The existing 86-family block is evaluated via v20ledger_eval.  This module
only writes v20rrsum_* validation tables and never touches upstream archives.
"""
from collections import defaultdict
from decimal import Decimal as D,localcontext
from functools import lru_cache
from math import comb
from importlib import import_module
from types import FunctionType
import argparse,json,time,gc
from flint import acb as C,arb as R,acb_mat as Mat,ctx
from v20ledger import read,results,points,colors
from v20rv_fuchs import B,half
from v20rb9 import compact
from v20rb9_fast import stage,second,beta_poly

# family source archive, initial system, exact compiler and transfer function
# None marks the two explicitly constructed base systems.
ADAPTERS={
    'master_68':('master_anti','compile_table','transfer',480),
    'master_one':('master_one','compile_one',None,480),
    'master_anti':('master_anti','compile_table','transfer',480),
    'rb7':('rb7_solve','compile_table','transfer',560),
    'rb7_twin':('rb7_twin','compile2','transfer2',620),
    'rb7_357':('rb7_compress','compile2','fastedge',980),
    'rb7_twelve':('rb7_twelve','full12','total',715),
    'rb7_cross':('rb7_cross','cross_table','cross',640),
    'rb7_equal':('rb7_equal','equal_table','equal',715),
    'rb7_48':('rb7_48','full48','transfer48',840),
    'rb7_39':('rb7_handoff','compile2','handoff',825),
    'rb7_296':('rb7_296','collapse','solve296',1015),
    'rb7_329':('rb7_329','compile329','skew',995),
    'rb9_mass':('rb9','compile0','transfer0',540),
    'rb9_one':('rb9_one','compile1','transfer1',540),
    'rb9_439':('rb9_439','compile439','transfer439',600),
    'rb9_253':('rb9_diag','compile_diag','transfer253',815),
    'rb9_257':('rb9_diag','compile_diag','transfer257',815),
    'rb9_448':('rb9_pair','compile_pair','transfer_pair',815),
    'pure281':('pure281_outer','compile281','transfer281',520),
    'recoil367':('recoil367','compile367','transfer',980),
    'rb14_same2':('rb14_eval','compile_exact','transfer',725),
    'rb14_heavy':('rb14_eval','compile_exact','transfer',725),
    'rb14_83':('rb14_polar_run','compile83','transfer9',850),
    'rb14_497':('rb14_polar','compile9','transfer9',850),
    'rb14_302':('rb14_polar','compile9','transfer9',875),
    'rb14_384':('rb14_sixred','compile6','transfer6',885),
    'rb14_585':('rb14_s12run','compile12','transfer12',875),
    'rb14_127':('rb14_s12run','compile12','transfer12',875),
    'rb14_585_127':('rb14_s12run','compile12','transfer12',875),
    'rb14_127_585':('rb14_s12run','compile12','transfer12',875),
    'rb14_361':('rb14_s12edge','compile5','transfer5',900),
    'rb14_243':('rb14_all','compile_groups','transfer_groups',1100),
    'rb14_335':('rb14_all','compile_groups','transfer_groups',1100),
}
POWERS=list(range(-6,1))

def euler(base,G,offset,h,N,angles,shift=None,reg=0):
    """Evaluate the last Fuchs system at z, and optionally its C-weight."""
    if any(u or inv for j,u,al,s,inv in G):
        G=compact(G)
    keys,U,P=stage(base,G,offset,h,N,reg)
    eta=2*h+1
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    delta=C(shift)if shift is not None else half**(4*N//5)
    F,Y=second(U,4*h-2+delta,4*h-1,{(k,0,0):v for k,v in P.items()},N)
    assert all(r==s==0 for k,r,s in Y)
    fixed=[z for z in angles if z!='C_parameter']
    values=defaultdict(dict)
    for z,V in F.values(fixed,N,vector=True).items():
        x=C(z)
        row=sum((w*V*x**k for (k,r,s),w in Y.items()),Mat(len(keys),1))
        norm=pref*x**(2*h-3)*(x*(1-x))**(h-1)
        for i,key in enumerate(keys):values[key][z]=norm*row[i,0]
    if 'C_parameter'in angles:
        lo=min(k for k,r,s in Y)
        W={k-lo:w for (k,r,s),w in Y.items()}
        dreg=7*delta if reg and (C(reg)-2*delta).contains(0) else 2*delta
        row=beta_poly(F,3*h-2+lo+dreg,h+1+dreg,N+32,W)
        for i,key in enumerate(keys):values[key]['C_parameter']=6*pref*row[i,0]
    return values

def function(fn):
    """Use private function globals so importing this driver never patches a solver."""
    scope=dict(fn.__globals__,outer=euler,outer_fast=euler)
    if 'transfer12' in fn.__code__.co_names:
        scope['transfer12']=function(scope['transfer12'])
    return FunctionType(fn.__code__,scope,
                        fn.__name__,fn.__defaults__,fn.__closure__)

def squared7(h,tab,N,angles,shift):
    """Combine all polynomials in L=1-x before applying contiguous rows.

    The input shift q^u=x^u alpha^(-u) must precede polynomial evaluation.
    """
    from v20rb7_solve import master,limits,mult,contig
    from flint import acb_poly as AP
    lim=limits(tab)
    base=master(h,lim,N)
    red=contig(h,lim,base)
    eta=2*h+1
    lo=min(sig[1]for wt,sig in tab)
    offset=min(sig[0]for wt,sig in tab)
    xx=AP([1,-1]);L=AP([0,1])
    @lru_cache(None)
    def mono(x,j):return xx**(x-offset)*L**(j-lo)
    @lru_cache(None)
    def factor(wt):
        p,I,n,a,d,T,hp,l,d0=wt
        return (mult(eta,p-I)*mult(h+l,d0-l)*h**hp*
                mult(h,a)*mult(h,d)/mult(2*h,a+d)/mult(2*eta+T-n,n))
    r=defaultdict(lambda:AP([]))
    b=[(h-1)**k for k in range(6)]
    for (wt,(x,j,u,al,s,inv)),row in tab.items():
        p,I,n,a,d,T,*_=wt
        k=p,n,a,a+d,T
        poly=mono(x+u,j)
        w=factor(wt)
        for m in range(inv+1):
            f=w*((-1)**m*comb(inv,m))
            for (i,c,jb),v in row.items():r[k,al-u+m,s,(i,c)]+=poly*(f*b[jb]*v)
    @lru_cache(None)
    def coeff(k):
        t=red(*k)
        top=max(j for j,i in t)
        return [AP([t.get((j,i),C(0))for j in range(top+1)])for i in range(3)]
    out=defaultdict(lambda:AP([]))
    for (k,a,s,key),v in r.items():
        for i,M in enumerate(coeff(k)):out[a,s,key,i]+=M*v
    G=defaultdict(dict)
    for (a,s,key,i),poly in out.items():
        for j,w in enumerate(poly.coeffs()):G[j+lo,0,a,s,0][key,i]=w.mid()
    return euler(base,G,offset,h,N,angles,shift,2*C(shift))

@lru_cache(1)
def quartets():
    from v20master_rr import read as rows
    return list(rows())

def prepare(name,ids,part=None):
    mod,compile_name,transfer,bits=ADAPTERS[name]
    lib=import_module('v20'+mod)
    T=[(i,e,v)for i,e,v in quartets()if i in ids]
    if part is not None:
        T=[(i,e,[q for q in v if colors[q[0]]==part])for i,e,v in T]
        assert all(v for i,e,v in T)
    assert sorted(ids)==[row[0]for row in T]
    ctx.prec=bits
    if name in ('rb14_heavy','rb14_same2'):
        from v20rb14_run import load
        tab=load(name.split('_')[1])
    elif name=='rb14_302' and (results.parent/'build'/'v20rb14'/f'polar_{colors.index(part)}.gz').exists():
        from v20rb14_302 import load302
        tab=load302(T)
    else:
        tab=getattr(lib,compile_name)(T)
    if name=='rb7':
        def calc(h,N,z,shift,reg):return squared7(h,tab,N,z,shift)
    elif name=='rb9_439':
        def calc(h,N,z,shift,reg):
            base,G=lib.project439(h,tab,N)
            return euler(base,G,0,h,N,z,shift)
    elif name=='master_one':
        def calc(h,N,z,shift,reg):
            maxc,G=lib.simplified(tab,h)
            c=3*h+maxc
            w=half.hypgeom_2f1(1,c,c+1)/c
            base=lib.Sys(Mat([[-c,1],[0,0]]),Mat([[0,-1],[0,0]]),Mat([[w],[1]]))
            return euler(base,G,0,h,N,z,shift,reg)
    else:
        f=function(getattr(lib,transfer))
        def calc(h,N,z,shift,reg):
            if name.startswith('rb7_'):
                return f(h,tab,N,z,shift,reg)
            out=f(h,tab,N,z,shift)
            if name=='rb14_83':
                for c,scale in [('FFA',-3),('FAA',1)]:
                    for k,y in out[83,'FFF'].items():out[83,c][k]=scale*y/2
            return out
    return calc,{i:{colors[c]for c,*_ in rows}for i,e,rows in T},bits

def circle(solver,angles,setting,fine,progress):
    calc,support,bits=solver
    n,r,N=setting
    assert n%2==0 and n>=8 and N>=70
    ctx.prec=bits
    ans=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:[R(0)]*7)))
    start=time.monotonic()
    shift,reg=('1e-25','1e-24')if fine else('1e-20','1e-19')
    for j in range(n//2+1):
        b=(C(r)*(C(2*j)/n).exp_pi_i()).mid()
        data=calc((1+b).mid(),N,angles,shift,reg)
        assert set(data)=={(i,c)for i,L in support.items()for c in L}
        weights=[b**(-k)*(1 if j in (0,n//2)else 2)/n for k in POWERS]
        for (i,c),row in data.items():
            assert set(row)==set(angles)
            for z,value in row.items():
                assert value.is_finite(),(b,i,c,z,value)
                arr=ans[str(i)][z][c]
                for k,w in enumerate(weights):
                    arr[k]+=(value*w).real.mid()
        if progress:print(setting,j,round(time.monotonic()-start,2),flush=True)
    return {i:{z:{c:[v.mid().str(26,radius=False)for v in row]for c,row in S.items()}
               for z,S in table.items()}for i,table in ans.items()}

def delta(a,b):
    assert set(a)==set(b)
    return max(abs(D(x)-D(y))/(1+abs(D(y)))for c,row in a.items()
               for x,y in zip(row,b[c],strict=True))

def archive_rows(data):
    if 'id'in data:return {str(data['id']):data['values']}
    return {str(i):data['shapes'][','.join(map(str,e))]
            for i,e in zip(data['ids'],data['masks'],strict=True)}

def evaluate(name,angles=points,extra=0,progress=False):
    angles=list(angles)
    if not angles or not all(z=='C_parameter'or 0<D(z)<1 for z in angles):
        raise ValueError('Use decimal open angles or C_parameter')
    if len(set(angles))!=len(angles):raise ValueError('Repeated angles')
    if '0.5'not in angles:angles.append('0.5')
    ref=read('v20'+name)
    rows=archive_rows(ref)
    cfg=[[n,r,max(N+15,120+32*j)+extra]for j,(n,r,N)in enumerate(ref['settings'])]
    if name=='rb7':cfg=[[16,'.016',208+extra],[20,'.011',244+extra]]
    assert len(cfg)==2
    # Keep 302's large polynomial transport within the per-colour working set.
    parts=sorted(rows['302']['0.5'])if name=='rb14_302'else [None]
    low,high={},{}
    for part in parts:
        solver=prepare(name,list(map(int,rows)),part)
        bits=solver[2]
        for j,archive in enumerate((low,high)):
            for i,t in circle(solver,angles,cfg[j],j,progress).items():
                for z,u in t.items():
                    row=archive.setdefault(i,{}).setdefault(z,{})
                    assert set(row).isdisjoint(u)
                    row.update(u)
        del solver
        gc.collect()
    assert set(low)==set(high)==set(rows)
    with localcontext() as dc:
        dc.prec=48
        diffs={i:{z:str(delta(low[i][z],v))for z,v in row.items()}for i,row in high.items()}
        checks={i:{z:str(delta(row[z],rows[i][z]))for z in set(row)&set(rows[i])}
                for i,row in high.items()}
    return dict(scope='Born bare RR dz in b=-epsilon. C_parameter integrated before Laurent expansion.',
        source='v20'+name+'.json',settings=cfg,bits=bits,powers=POWERS,
        circle_shifts=diffs,archive_shifts=checks,by_id=high)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('groups',nargs='+',choices=list(ADAPTERS))
    p.add_argument('--angles',nargs='+',default=points)
    p.add_argument('--extra',type=int,default=0)
    p.add_argument('--progress',action='store_true')
    p.add_argument('--save',action='store_true')
    a=p.parse_args()
    for name in a.groups:
        t=time.monotonic()
        obj=evaluate(name,a.angles,a.extra,a.progress)
        if a.save:
            if a.angles!=points:raise ValueError('Archive only the standard grid')
            dest=results/f'v20rrsum_eval_{name}.json'
            temp=dest.with_suffix('.part')
            temp.write_text(json.dumps(obj,indent=1,sort_keys=True)+'\n',encoding='utf8')
            temp.replace(dest)
        else:print(json.dumps(obj,indent=1))
        print(name,round(time.monotonic()-t,2),[max(D(y)for row in obj[k].values()for y in row.values())for k in ('circle_shifts','archive_shifts')],flush=True)
        gc.collect()
if __name__=='__main__':main()

