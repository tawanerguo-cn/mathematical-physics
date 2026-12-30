"""Slow independent tests using the old split-domain amplitude transport and direct tanh-sinh."""
from amplitude_qqg import stripped
from primary_match import project
from loc3 import evaluate,ROOT,mp
import json,time
def run():
    mp.dps=49
    out={}
    for z in ('0.37','0.03','0.92'):
        t=time.monotonic()
        vals=evaluate(z)
        out[z]=d={}
        for k,b in zip(('A','logS','logS2','H0','extra'),project(z,52)):
            d[k]=dict(reference=b,gpl=vals[k],difference=b-vals[k])
            print(z,k,mp.nstr(b-vals[k],5),round(time.monotonic()-t,2),flush=True)
        for k in ('E11','E20'):
            b=-8*stripped(z,nmax=144,f=mp.mpf,channel=k)
            d[k]=dict(reference=b,gpl=vals[k],difference=b-vals[k])
            print(z,k,mp.nstr(b-vals[k],5),round(time.monotonic()-t,2),flush=True)
        (ROOT/'results/loc3_mp.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    assert max(abs(r['difference']) for d in out.values() for r in d.values())<mp.mpf('1e-31')
def nlo_integral(step=37):
    import nlo
    from loc3 import moment
    mp.dps=50
    names=['Blc','Bnlc','Bqq']
    ans={k:[mp.zero]*9 for k in names}
    for j in range(-4*step,4*step+1):
        h=mp.mpf(j)/step
        x=mp.exp(-mp.pi*mp.sinh(h))
        z=1/(1+x)
        dt=6*(z*z*x)**2*mp.pi*mp.cosh(h)/step
        for name,f in zip(names,nlo._raw(z,names)):
            for k in range(9):
                ans[name][k]+=dt*z**k*f
    out={}
    for name in names:
        err=[abs(a-mp.mpf(str(moment(name,k).evalf(55)))) for k,a in enumerate(ans[name])]
        out[name]=dict(direct=ans[name],abs_error=err)
        print(name,'max moment error',mp.nstr(max(err),6),flush=True)
    (ROOT/'results/loc3_nlo_mom.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    assert max(max(v['abs_error']) for v in out.values())<mp.mpf('1e-24')
if __name__=='__main__':
    nlo_integral()
    run()
