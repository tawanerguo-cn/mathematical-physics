"""Compact a measured-leaf transfer via a ratio and check candidate variable orders."""
from v20rfbeam_extra_base import *
from v20rfseven import Chart,paths,check
from v20jseven_path import change,pp,ring,Set,deg
from v20rayform import fkey

def ratio(D,E,var,a,h):
    # x_orig=x/(1+c), c_orig=xc/(1+c).
    x,c=[ring().gens()[j]for j in (a,h)]
    def sub(f):
        P=pp(f)
        if deg(f)[a]==deg(f)[h]==0:return [(P,1)]
        px,pc=P.derivative(a),P.derivative(h)
        rest=P-x*px-c*pc
        assert not any(u.derivative(j)for u in (px,pc)for j in (a,h))
        if px==pc:return [(rest+x*px,1)]
        return [(rest*(1+c)+x*(px+c*pc),1),(1+c,-1)]
    return change(D,E,sub,[(x,1),(1+c,-2)],var)

def detail(k,T,mode='ratio',show=False):
    p,m=pattern(k);R=Chart(p,(m,))
    E=R.expression(make_input(T))
    if show:print('bare',[(str(pp(f)),min(k[i]for k in E),max(k[i]for k in E))for i,f in enumerate(R.R.K.keys)],flush=True)
    D,E,var=R.lean(E)
    a,h=(0,7) if p==(0,1)else (1,9)
    if mode in ('ratio','pair','scale'):
        D,E=ratio(D,E,var,a,h)
        if mode=='pair':D,E=ratio(D,E,var,0,8)
        if mode=='scale':
            assert p==(0,1)
            D,E=ratio(D,E,var,2,0)
    if mode in ('outer',):D,E=ratio(D,E,var,0 if p==(1,2)else 1,8 if p==(1,2)else 10)
    P=paths(D,var)
    if mode=='scale':P=[t for t in P if 0 in t[1]]
    if show:
        print('ratio',mode,len(E),[(str(pp(f)),int(m[0,0]))for f,m in D.items()if len(f)>1],flush=True)
        print(P[:2],next((t for t in P if t[1][0]==h),None),flush=True)
    return D,E,P

if __name__=='__main__':
    import sys
    L=orientation(split()[1])
    for k in sys.argv[1:]or ('01_13','12_13','23_11','12_11'):
        G=L[k]
        for c in sorted(G,key=lambda a:len(G[a])):
            print(k,c)
            D,E,V=detail(k,G[c],'ratio',True)
            if k=='12_13':
                for mode in ('pair','outer'):detail(k,G[c],mode,True)
            break

