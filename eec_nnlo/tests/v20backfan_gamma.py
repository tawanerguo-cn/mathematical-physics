"""Evaluate the unreduced Euler integrals at generic b and compare all tree Gamma quotients."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from functools import lru_cache
import json
from mpmath import mp
from v20input import results
from v20backfan_uv import betaform as uv,rows
from v20backfan_four import betaform as rr,groups,series
from v20backfan_six import betaform as six,arms
from v20input import getlines
mp.dps=58

def case(b):
    @lru_cache(None)
    def g(x):return mp.gamma(x)
    def B(x,y):return g(x)*g(y)/g(x+y)
    def R(t,nu):return g(h)*g(t)*g(h+nu)*g(-t-nu)/(g(h-t)*g(-nu)*g(h+t+nu))
    def val(p):return mp.polyval([mp.mpf(str(x))for x in reversed(list(p))],b)
    def ratio(pq):return val(pq[0])/val(pq[1])
    def check(k,l,r):
        err=abs(l/r-1)
        assert err<mp.mpf('1e-45'),(k,l,r,err)
        d[k]=[d[k][0]+1,max(d[k][1],err)]
    h=1+b
    d={k:[0,mp.mpf(0)]for k in ('UV','RR4','RR6')}
    C4=g(1-3*b)*g(1+3*b)*g(1-2*b)
    for a,q,e,r,s in set(r[4]for r in rows()):
        nu=-1-4*b
        t=q+2*h-e+nu
        x=a+2*h-e+nu
        l=R(h-e,nu)*B(t,s-t)*B(x,3+r+s-t-x)/(2*h*g(h)**2)
        check('UV',l,C4*ratio(uv(a,q,e,r,s)))
    print('UV',d['UV'],flush=True)
    C5=g(1-b)**2*g(1+3*b)**2*g(1-3*b)/g(1+4*b)
    tiles=set()
    for i,perm,c,z,co,F in groups():
        for n in range(z+3,1):
            tiles.update((n,v)for v,p in series(co,n,n-z-3)if p)
    for n,vv in sorted(tiles):
        a,p,e,u,v,A,C,J,K,r=vv
        t=2*h+e+v+K;w=-1-n-4*b+r
        X=h+a+t+w;Y=h+p-t
        L=3-n+b+h+u-A;M=3-n+b+h+v-C
        l=B(h+u,-J-h-u)*B(h+v,-K-h-v)*R(t,w)*B(X,L-X)*B(Y,M-Y)/(2*h*h*g(h)**3)
        check('RR4',l,C5*ratio(rr(n,vv)))
    print('RR4',d['RR4'],flush=True)
    C6=g(1+b)*g(1-3*b)*g(1+3*b)*g(1-5*b)*g(1+5*b)*g(1+4*b)/(g(1+2*b)*g(1+6*b))
    svec=set()
    for e,L in getlines('RR'):
        for _,_,den,E in arms(e):
            for _,_,z,*_ in L:
                t=tuple(map(int,z))
                if sum(k*y[0]for k,y in zip(t,E))-den[0]!=-4:continue
                svec.add(tuple(sum(k*y[i]for k,y in zip(t,E))-den[i]for i in range(1,len(den))))
    for m in sorted(svec):
        a,q,u,v,x,y,A,C,K=m
        w=-1-6*b;t=2*h+u+v+K
        r=q+h+t+w;s=a+h+t+w
        l=B(h+x,h+y)*B(h+v,-K-h-v)*R(t,w)*B(r,-C-r)*B(s,3-b-A-C-r-s)/(2*h*g(h)**3)
        check('RR6',l,C6*ratio(six(m)))
    print('RR6',d['RR6'],flush=True)
    return {k:[i,str(v)]for k,(i,v) in d.items()}
if __name__=='__main__':
    report=case(mp.mpf(7)/47)
    (results/'v20backfan_gamma.json').write_text(json.dumps(dict(b='7/47',precision=mp.dps,checks=report),indent=1)+'\n',encoding='utf8')
