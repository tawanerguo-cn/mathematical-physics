"""Preintegrated secondary C-tensor in the two-primary rest-frame coordinates."""
from v20ab_stablemix import *
from pathlib import Path
RDIR=ROOT/'build/v20cmab'
RDIR.mkdir(exist_ok=True,parents=True)
alpha=A*(a+b)-2*u*(1-b)
beta=B*(a+b)-2*u*(1-a)
projectors={
 'avg':[F.make(1),A**2/(12*u),(A*B-2*u*S)/(12*u),B**2/(12*u)],
 'zz':[F.make(1),alpha**2/(4*u*D),alpha*beta/(4*u*D),beta**2/(4*u*D)],
 'xx':[F.make(1),S*G/D,-S*G/D,S*G/D],
 'cx':[F.make(0),2*alpha, beta-alpha,-2*beta],
}
def stable(name,src,raw):
    P=projectors[name]
    q=src=='q'
    st=time.time()
    p={k:sum(v*r[k]for v,r in zip(P,raw)if k in r)for k in raw[0]}
    print(src,name,'projection',round(time.time()-st,2),flush=True)
    p=stabilize('qp' if q else 'gp',p)
    if q:
        hh=S*(1-x)/2
        for k in p:p[k]*=hh
        B0=sum(v*w for v,w in zip(P,ker.born(S,A,B,u)))
        tau=(-2*(1-x)+(1-x)**2/2)/x
        p['const']-=tau*B0
        p['B0']=B0
    else:
        p={k:v*S*x*x/4 for k,v in p.items()}
        mu=u+(B+(1-x)*A)/2
        dD=u*(B+u+(1-x)*H)
        cs=dD+x*A*mu+x*S*(u+(1-x)*A)/2
        p['const']+=p['J3241']*mu/(cs*dD)
    print(src,name,'total',round(time.time()-st,2),[(k,len(v.n),len(v.d))for k,v in p.items()],flush=True)
    return p
def gen(src,names):
    raw=rows(src,True,True)
    for name in names:
        fn=RDIR/(src+'_'+name+'.json')
        if fn.exists():continue
        t=stable(name,src,raw)
        data={k:[pdata(p.n),pdata(p.d)]for k,p in t.items()}
        fn.write_text(json.dumps(data,separators=(',',':')),encoding='utf8')
if __name__=='__main__':
    from v20rfguard import guard
    guard(920)
    import sys
    for src in sys.argv[1:]or ['q','g']:gen(src,projectors)

