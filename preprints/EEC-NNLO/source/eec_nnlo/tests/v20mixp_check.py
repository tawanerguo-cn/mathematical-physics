"""Physical five-body traces: both analytic energy formulas and an independent tanh-sinh."""
from v20mixp import *
from mpmath import mp
def mpq(r):return mp.mpf(int(r.p))/int(r.q)
def quadrature(p,q,a,u,v):
    n=38
    a=mpq(a)
    h=mp.one/n
    p,q=([mpq(x)for x in f.coeffs()[::-1]]for f in (p,q))
    out=[mp.zero]*5
    for j in range(-5*n,5*n+1):
        y=j*h;s=mp.pi*mp.sinh(y);r=mp.exp(-s)
        t=1/(1+r)
        w=mp.polyval(p,t)/mp.polyval(q,t)*h*mp.pi*mp.cosh(y)*r*t*t
        L=(u+v)*mp.log(t)-v*s-v*mp.log1p(a*t)
        for k in range(5):
            out[k]+=w
            w*=L/(k+1)
    return out
def check(ch,tab,src,u,v,det):
    a=ch['a']
    output={}
    reduced_all=reduced(tab,ch)
    for t in [F(2,7),F(4,5)]:
        direct=evaluate_raw(tab,ch,t)
        for name,(p,q) in reduced_all.items():assert direct[name]==p(t)/q(t)
    for col,(p,q) in reduced_all.items():
        calc,bounds,n=geometric(p,q,a,u=u,v=v,N=168,dps=105)
        if not v:
            exact=li(p,q,u=u,dps=155)
            assert all(a.overlaps(b) for a,b in zip(calc,exact)),(src,col,calc,exact)
        independent=quadrature(p,q,a,u,v)
        delta=[abs(mp.mpf(x.mid().str(64,radius=False))-y)for x,y in zip(calc,independent)]
        assert max(delta)<mp.mpf('1e-29'),(src,col,delta)
        assert max(float(x.rad())for x in calc)<1e-24

        row=dict(degree=[p.degree(),q.degree()],panels=n,li_intersection=not v,
                 balls=[x.str(38)for x in calc],truncation_bound=list(map(float,bounds)),
                 radius=[float(x.rad())for x in calc],direct_difference=list(map(float,delta)))
        output[col]=row
    return dict(z=str(ch['z']),detectors=list(det),u=u,v=v,source=src,columns=output)
def run():
    result=[]
    for src in ['RRg','RRq','RRi','RRs']:
        tic=time.perf_counter()
        tab=grouped(src)
        print(src,'rows',len(tab),'load',time.perf_counter()-tic,flush=True)
        for u,v,z,det in [(2,0,F(1,2),(0,4)),(2,2,F(3,4),(3,4)),(0,0,F(1,4),(0,1))]:
            ch=chart(z,standard(),det)
            row=check(ch,tab,src,u,v,det)
            result.append(row)
            print(src,z,det,{k:q['degree']for k,q in row['columns'].items()},round(time.perf_counter()-tic,3),flush=True)
    count=sum(len(r['columns']) for r in result)
    obj=dict(count=count,scope='Detector-energy integral on fixed rational rays only. No integration over the other six coordinates.',
             powers=list(range(5)),examples=result)
    (ROOT/'results/v20mixp_check.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':
    with mp.workdps(80):
        with ctx.workdps(100):run()
