"""Truncated multiplication with polynomial rational outer moments.
Truncation precedes the final radial integration, retaining its possible 1/b."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_join import *
from flint import fmpq_series as Seq
from collections import defaultdict
def shifted(w,shift=3,prec=8):
    u,v=w.u,w.v
    if not u:return P()
    i=next(j for j,x in enumerate(v.coeffs())if x)
    if i>shift:
        assert not any(u.coeffs()[:i-shift])
        a=u.coeffs()[i-shift:]
    else:a=[Q(0)]*(shift-i)+u.coeffs()
    return P((Seq(a,prec=prec)/Seq(v.coeffs()[i:],prec=prec)).coeffs())
@cache
def angularpf(system,i,j,f,c,prec):
    a=ang(system,i,j,f,c)
    # Collect as U^p(1-U)^q(1+U)^g before decomposing.
    o=defaultdict(P)
    for (idx,u,y,k),q in a.items():
        x=shifted(q,1,prec)
        if not x:continue
        for A,n,r in pf((u,y,k)):o[idx,A,n]+=x*r
    return {k:p for k,p in o.items()if p}
@cache
def mulpf(a,n,d,y):
    if not a:return pf((n+d,y,0))
    if a==1:return tuple((j,k,r*((-1)**abs(n)))for j,k,r in pf((d,y+n,0)))
    assert a==-1
    return pf((d,y,n))
def quick(raw,chi,hi):
    prec=hi+5
    out=defaultdict(P)
    for (c,m,p),w in raw.items():
        d,y,i,j,r,l=S[m]
        if r:
            i,j,r,l=j,i,l,r
            X,Y,t,h,C,D=p;p=X,Y,h,t,D,C
        system=chi+i,chi+j,l,2*chi+d,chi+y
        d,y,i,j,C,F=p
        v=shifted(w,2,prec)
        if not v:continue
        for (idx,a,n),u in angularpf(system[:3],i,j,F,C,prec).items():
            w=u.mul_low(v,prec)
            if not w:continue
            for h,k,t in mulpf(a,n,d,y):
                out[c,system,h,k,idx]+=w*t
    return {k:R(u,U**3)for k,u in out.items()if u}
def run(hi=-1,limit=12,startat=1):
    start=time.monotonic()
    raw=grouped();cuts=pairtab(raw)
    print('input',len(raw),len(cuts),round(time.monotonic()-start,2),flush=True)
    for t in range(startat,limit+1):
        fn=fc.DST/f'sample_{hi}_{t}.json'
        if fn.exists():continue
        D=quick(raw,t,hi+1)
        print('projected',t,len(D),round(time.monotonic()-start,2),flush=True)
        H=evaluate(D,hi+1);I=joint(cuts,t,hi+2)
        fn.write_text(json.dumps(dict(chi=t,hi=hi,single=digest(H),joint=digest(I)),indent=1)+'\n',encoding='utf8')
        print(t,len(H),len(I),round(time.monotonic()-start,3),flush=True)
        angularpf.cache_clear();ang.cache_clear();euler.cache_clear()
if __name__=='__main__':run()
