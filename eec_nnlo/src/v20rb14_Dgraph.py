"""Exact linear recurrence graph for large quartet source tables.

The ordinary and end-point recurrences are shared verbatim with the direct
rational code. Only the carrier for their coefficients changes.
"""
from v20rb14_Dcache import *
from v20rb14_regular import regular,line,line_powers
from v20rb14_reduce import Rr,reduce9,lower_powers,one,zero,h,l,xx,eta,H
from types import FunctionType
from math import lcm
import subprocess
from v20rfseven_guard import usage

build=root/'build/v20rb14'

def plan(tab,early=False):
    leaves=[]; edges=[]; factors={}; degree=[]
    class Weight:
        __slots__=('terms','index')
        def __init__(self,terms=(),index=None):
            self.terms=terms
            self.index=index
        def __bool__(self):
            return self.index is not None or bool(self.terms)
        def __len__(self):
            return 1 if self.index is not None else len(self.terms)
        def pending(self):
            if self.index is not None:return ((self.index,one),)
            return self.terms
        def __add__(self,other):
            if not self:return other
            if not other:return self
            if len(self)>16:self.put()
            return Weight(self.pending()+other.pending())
        def __sub__(self,other):
            return self+(-other)
        def __neg__(self):
            return self*(-one)
        def __mul__(self,poly):
            if not self or not poly:return Weight()
            if self.index is None and len(self.terms)==1:
                ((k,a),)=self.terms
                return Weight(((k,a*poly),))
            return Weight(((self.put(),poly),))
        def put(self):
            if self.index is None:
                assert self.terms
                merged=defaultdict(zero)
                for i,p in self.terms:merged[i]+=p
                row=[]; a=b=0
                for i,p in merged.items():
                    if not p:continue
                    key=tuple((int(j),int(k),int(t)) for (j,k,r),t in p.terms())
                    assert all(t.q==1 and not r for (j,k,r),t in p.terms())
                    row.append((i,factors.setdefault(key,len(factors))))
                    a=max(a,degree[i][0]+max(j for j,k,t in key))
                    b=max(b,degree[i][1]+max(k for j,k,t in key))
                self.index=len(degree)
                self.terms=()
                degree.append((a,b))
                edges.append(row)
            return self.index
    def leaf(poly):
        r,s,_=poly.degrees()
        num=len(leaves)
        leaves.append(poly)
        degree.append((int(r),int(s)))
        return Weight(index=num)
    if early:
        # Start before the polar shifts. The fractional 1/(j-1) factors
        # were already absorbed into the rational leaves by lower_powers.
        tags,off,j0,T0,R0=tab
        seed=tags,off,j0,{q:leaf(v)for q,v in T0.items()},{q:leaf(v)for q,v in R0.items()}
        sc=dict(reduce9.__globals__,zero=Weight,lower_powers=lambda t:t)
        polar=FunctionType(reduce9.__code__,sc,reduce9.__name__,reduce9.__defaults__)
        tags,pk,meta,U,D,P=polar(None,False,seed)
    else:
        tags,pk,meta,V,B,W=tab
        U={q:leaf(v)for q,v in V.items()}
        D={q:leaf(v)for q,v in B.items()}
        P={}
    # Private globals keep the exact solver available for coefficient checks.
    scope=dict(regular.__globals__,arithmetic=lambda t:(Weight,h,l,xx,eta,H))
    for f in (regular,line_powers,line):
        scope[f.__name__]=FunctionType(f.__code__,scope,f.__name__,f.__defaults__)
    spec,pref,F,B0=reg=scope['regular']((tags,pk,meta,U,D,P),False)
    shift,R=scope['line'](reg,D,False)
    ids=[(k,q,v.put())for k,t in enumerate((F,R,P))for q,v in t.items()]
    return (tags,pk,meta,spec,pref,shift),ids,leaves,list(factors),edges,degree

def do_graph(tab,label,probe=False,consume=False,early=False):
    st=time.monotonic()
    meta,ids,leaves,factors,edges,degs=plan(tab,early)
    dim=len(meta[0])
    deg=max(a for a,b in degs)
    height=max(degs[k][1]for _,_,k in ids)
    print('graph',len(leaves),len(edges),len(factors),len(ids),dim,deg,height,time.monotonic()-st,usage(),flush=True)
    build.mkdir(exist_ok=True,parents=True)
    input=build/(label+'_graph.in')
    out=build/(label+'_graph.out')
    def put(f,r):f.write(' '.join(map(str,r))+'\n')
    den=1
    for v in leaves:
        for t in v.coeffs():den=lcm(den,int(t.q))
    with input.open('w',encoding='ascii') as f:
        put(f,(len(leaves),len(edges),len(factors),len(ids),dim,deg,height))
        for p in factors:put(f,[len(p),*(u for m in p for u in m)])
        for row in edges:put(f,[len(row),*(u for m in row for u in m)])
        put(f,[k for _,_,k in ids])
        for v in leaves:
            put(f,[len(v),*(u for (j,k,r),t in v.terms()
                            for u in (int(j),int(k),int(r),int(t.p)*(den//int(t.q))))])
    print('graph source',input.stat().st_size,time.monotonic()-st,usage(),flush=True)
    del leaves,edges,factors,degs
    if consume:
        tab[3].clear()
        tab[4].clear()
    cmd=[build/'dag.exe',input,out]
    if probe:
        subprocess.run([*cmd,'probe'],check=True)
        return
    subprocess.run(cmd,check=True)
    W={}if early else tab[-1]
    # Recover sparse coefficients in h,L,tag. Use one tag at a time.
    data=defaultdict(dict)
    F={};R={}
    def finish():
        for i,t in data.items():
            if not t:continue
            z,q,_=ids[i]
            dest=(F,R,W)[z]
            dest[q]=dest.get(q,zero())+Rr.from_dict(t)
        data.clear()
    with out.open(encoding='ascii')as f:
        last=-1
        for txt in f:
            tag,i,k,*cols=map(int,txt.split())
            if tag!=last:finish();last=tag
            for j,t in enumerate(cols):
                if t:data[i][j,k,tag]=Q(t,den)
    finish()
    if early and not W:
        # With both polar columns zero the direct recurrence defaults to
        # k0=1. A graph postpones that cancellation until interpolation.
        tags,pk,*tail=meta
        meta=(tags,(1,*pk[1:]),*tail)
    print('graph final',len(F),len(R),sum(len(v)for v in R.values()),time.monotonic()-st,flush=True)
    return *meta,W,F,R

def prepare_graph(T,label,probe=False,check=False,early=False):
    (info,top,E,Y),rows=prepareD(T,True)
    print('ordinary source MiB',usage(),flush=True)
    tab=lower_powers(rows) if early else reduce9(None,True,rows)
    if early and check:direct=reduce9(None,True,rows)
    del rows
    print('polar MiB',usage(),flush=True)
    obs=do_graph(tab,label,probe,not check,early)
    if probe:return
    if check:
        if early:tab=direct
        tags,pk,meta,V,B,W=tab
        spec,pref,F,B0=reg=regular(tab,True)
        q,R=line(reg,B,True)
        expect=tags,pk,meta,spec,pref,q,W,F,R
        print('exact table equality:',[x==y for x,y in zip(obs,expect)],flush=True)
        assert obs==expect
    *meta,W,F,R=obs
    return (info,top,meta),(E,Y,W,F,R)

def early_graph(T,label):
    return prepare_graph(T,label,early=True)

if __name__=='__main__':
    import sys
    label=sys.argv[1]
    i,j=map(int,label.split('_'))
    T=sample(i,j)
    prepare_graph(T,'dagtest'+label,'probe'in sys.argv,'check'in sys.argv,'early'in sys.argv)

