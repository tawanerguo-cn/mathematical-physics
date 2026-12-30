"""Contract the 13 real numerator tables in the interior and compare the four solved cases."""
from v20master_general import (read,kind,trace_blocks,poch,shifted,root,json,defaultdict)
from v20master_one import simplified,compile_one
from v20master_anti import grouped,compile_table,reduce_bases,C,B,ctx
from math import fsum,isfinite

def reference(T,h,q,alpha,s):
    ctx.prec=156
    h,q,alpha,s=map(lambda x:C(str(x)),(h,q,alpha,s))
    x=q*alpha
    P=2*h+4
    V=h+5
    t=x/(x-1)
    a=reduce_bases(h,grouped(compile_table([z for z in T if z[0] in (68,189)]),h))
    m,b=simplified(compile_one([z for z in T if z[0] in (193,451)]),h)
    c=3*h+m
    F=[t.hypgeom([1,1,1],[P,V]),t*t.hypgeom([2,2,2],[P+1,V+1])/(P*V),C(1)]
    G=[x.hypgeom_2f1(1,c,c+1)/c,C(1)]
    ans=defaultdict(lambda:C(0))
    for W,Y,p in ((a,F,-1),(b,G,0)):
        for (j,u,al,s0,inv),v in W.items():
            coeff=B(h,h)*(1-x)**(j-2*h-1)*q**u*alpha**al*(1-s)**s0*(1-alpha)**inv*x**p
            for (key,g),weight in v.items():ans[key]+=weight*Y[g]*coeff
    return {k:float(v.real) for k,v in ans.items()}

def check(h=6.375,q=.4,alpha=.008,s=.32,N=4):
    from v20master_rr import colors
    x=q*alpha
    T=[row for row in read() if kind(row[1])=='mass13']
    ref=reference(T,h,q,alpha,s)
    rows=[]
    for idx,e,tab in T:
        weights=defaultdict(list)
        for c,n,m,a,d in tab:
            for K,(f,u,v,r,j,p),w in trace_blocks(e,m):
                weights[colors[c],K].append(
                    a/d*(h-1)**n*float(w)*x**f*q**u*alpha**v*(1-s)**r*(1-alpha)**j*h**p)
        vals=defaultdict(list)
        cache={}
        for (c,k),Z in weights.items():
            coeff=fsum(Z)
            if not coeff:continue
            if k not in cache:
                kernel=shifted(k,h)
                Y=kernel.coefficients(N)
                val=fsum(a*x**(i+shift) for shift,b in Y.items() for i,a in enumerate(b))
                cache[k]=val*kernel.prefactor()*poch(2*h+1,k[0])
                assert isfinite(cache[k])
            vals[c].append(coeff*cache[k])
        sums={c:fsum(vals[c]) for c in vals}
        match={c:abs(t/ref[idx,c]-1) for c,t in sums.items() if (idx,c) in ref and ref[idx,c]}
        print(idx,len(cache),match,flush=True)
        rows.append(dict(id=idx,count=len(tab),blocks=len(cache),inner=sums,relative=match))
    return dict(scope='Quartet kernel after contraction of the raw colour table. Outer rho,s,q not integrated.',
                h=h,q=q,alpha=alpha,s=s,x=x,N=N,rows=rows)

if __name__=='__main__':
    result=check()
    (root/'results/v20master_trace.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
