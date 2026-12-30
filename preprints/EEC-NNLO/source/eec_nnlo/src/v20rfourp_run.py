"""Reduce either triangle over the three conditional variables, with independent files per chart."""
from v20rfourp_data import *
from v20rfguard import guard
import os,sys,gc,contextlib,io,psutil
def save(path,data):
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(data,default=str,separators=(',',':'))+'\n',encoding='utf8')
    os.replace(tmp,path)
def path0(i,c,j):return results/f'v20rfourp_{i}_{c}_{j}.json'
def power_series(x,s):
    if not x:return ss(0)
    n=x.val()
    if n+s<0:raise ArithmeticError((n,s,x))
    a=x.u.coeffs();d=x.v.coeffs()
    u=next(i for i,v in enumerate(a)if v);h=u-n
    return Series([0]*(s+n)+a[u:],prec=8)/Series(d[h:],prec=8)
@lru_cache(None)
def cached_lambda(i,nu,eta,A,g):
    u,G,L=triangle(i,nu,eta,A,g)
    r=-min(y.val()for y in L.values())
    return u,G,r,tuple((e,k,power_series(y,r))for(e,k),y in L.items())
@lru_cache(None)
def cached_spin(j,p,q,g):
    V=spherical(j,p,q,g);r=-min(x.val()for x in V.values())
    return r,tuple((k,power_series(y,r))for k,y in V.items())
def weights(i,j,D):
    n,G0=norm();T={}
    for (p,x,y,v,f,q,g,nu,eta,A),z in D.items():
        r,G,L0,V=cached_lambda(i,nu,eta,A,g)
        Z,Y=cached_spin(j,f,q,g);F=combine(G0,G)
        value=power_series((n*Q(-1,4)**g)*z*r,3-Z-L0)
        for (u,w,h0,h1,l),coef in Y:
            P=value*coef
            if not P.length():continue
            outer=(0,w+x-g,y-g,h0,h1,v)
            shift0=add(p,(0,0,u,0,0))
            for e,k,y0 in V:
                addterm(T,(add(shift0,e)+outer,6*l+k,F),P*y0)
    return {k:y for k,y in T.items()if y.length()}
def solve(i,c,j,engine,show=False):
    st=time.monotonic()
    P=psutil.Process()
    def log(*args):print(i,c,j,*args,'time',round(time.monotonic()-st,2),'rss',P.memory_info().rss//1048576,flush=True)
    D=read(i,c,j);W=weights(i,j,D)
    log('weights',len(D),len(W))
    E=first(engine,W);del W
    log('first',len(E))
    F=grouped(1,engine,E,show);del E
    log('second',len(F))
    G=grouped(2,engine,F,show);del F
    log('third',len(G))
    out=[[a,g,list(map(str,v.coeffs()))]for (p,a,g),v in G.items()if v.length()]
    lo=min((min(m for m,w in enumerate(z)if Q(w))for a,g,z in out),default=8)
    obj=dict(i=i,c=c,j=j,records=len(D),valuation=lo,rows=out)
    log('valuation',lo)
    save(path0(i,c,j),obj)
    return obj
def run(I=(1,2),C=colors,J=(0,2,1),show=False):
    guard(900)
    for j in J:
        todo=[(i,c)for i in I for c in C if not path0(i,c,j).exists()]
        if not todo:continue
        engine=Fast(j)
        for i,c in todo:
            solve(i,c,j,engine,show)
            engine.clear();gc.collect()
if __name__=='__main__':
    if len(sys.argv)==4:run([int(sys.argv[1])],[sys.argv[2]],[int(sys.argv[3])],True)
    else:run()
