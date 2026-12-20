"""Exact angular reduction followed by an independent numerical integral."""
from v20mixorbit import *
from v20mixp import chart,evaluate_raw
from v20sing_rrbound import Bounded,ctx
import numpy as np,sys
def exact_point(tab,sh,ans,angle=F(1,5),t=F(2,7)):
    x=angle;h=1+x*x
    c=(1-x*x)/h;s=2*x/h
    p,b,K=sh['p'],sh['b'],sh['K']
    spin=[];factor=F(1)
    for u,(a,y) in zip(p,b):
        v=K*u+a*c-y*s;d=a*s+y*c
        spin.append((u,(v,d)))
        factor*=u*u/sh['U']*(v*v+d*d)/sh['V']
    ch=chart(sh['z'],spin,sh['det'])
    raw=evaluate_raw(tab,ch,t)
    r=t/(1-t)
    for k,(N,D) in ans.items():
        assert N(x,r)/D(x,r)==raw[k]*(1-t)**2/(h*factor),k
def direct(N,D,n=68,m=96):
    Real=np.longdouble
    g,l=np.polynomial.legendre.leggauss(n)
    t=(g.astype(Real)+1)/2
    r=t/(1-t)
    w=np.tan((np.arange(m,dtype=Real)+.5)*np.arccos(Real(-1))/m)
    def grid(p):
        a,b=map(int,p.degrees())
        c=np.zeros((a+1,b+1),dtype=Real)
        for (i,j),e in p.terms():c[int(i),int(j)]=Real(str(e.p))/Real(str(e.q))
        return np.polynomial.polynomial.polyval(w,np.polynomial.polynomial.polyval(r,c.T)).T
    num,den=grid(N),grid(D)
    assert num.shape==(m,n)
    vals=(num/den)*(1+w[:,None]**2)/(1-t[None,:])**2
    return float(np.sum(vals.mean(0)*l/2))

def check(src,dps=145,order=230):
    sh=shape()
    tic=time.perf_counter()
    tab=grouped(src)
    ans=rational_orbit(tab,sh)
    print('ready',src,len(tab),round(time.perf_counter()-tic,2),flush=True)
    exact_point(tab,sh,ans)
    record={}
    for k,(N,D) in ans.items():
        print(k,N.degrees(),D.degrees(),flush=True)
        vals,info=decompose(N,D)
        print(info,flush=True)
        assert vals and max(q[-1]for q in info)<=4
        with ctx.workdps(dps):
            p=Bounded(vals)
            value=p.value(order,.26)
            a=direct(N,D);b=direct(N,D,104,160)
            v=dict(num=list(map(int,N.degrees())),den=list(map(int,D.degrees())),terms=info,
                   ball=value.str(40),tail=float(p.tail.upper()),radius=float(value.rad()),
                   cuts=len(p.cuts)-2,steps=p.steps,quadrature=[a,b],difference=[a-float(value),b-float(value)])
            print(k,{a:d for a,d in v.items()if a not in ('terms',)},round(time.perf_counter()-tic,2),flush=True)
            assert abs(v['difference'][-1])<1e-7*(1+abs(float(value)))
            record[k]=v
    data=dict(src=src,z=str(sh['z']),detectors=sh['det'],integrals=record,order=order,dps=dps,
              scope='Only conditional on the five unintegrated shape variables. Rational tree, no regulator derivatives.')
    (ROOT/f'results/v20mixorbit_{src}.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':
    for src in (sys.argv[1:]or['RRq','RRs','RRi','RRg']):check(src)
