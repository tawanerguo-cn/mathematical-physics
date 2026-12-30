"""Independent MCFM checks of the spin projection on every SS chart."""
from v20ab_hss import solve,ROOT,ctx
from v20ab_hval import charts
from abrr_virt_mp import phase,amplitude,mp
import json

def check(z,point,which):
    vals=solve(z,None,True,point)
    p=list(map(mp.mpf,point))
    z=mp.mpf(z)
    q=1/(1+mp.sqrt(1-z))
    rows=[]
    for j in which:
        i,h,k=charts[j]
        def mon(v):return mp.fprod(a**b for a,b in zip(p,v))
        X=q*mon(i)
        Y=(1-X)/(1-z*X)
        r=mon(h)/2
        t=mon(k)/2
        if j>=2:t=1-t
        g=z*X*Y
        S=(1-t)*(1-g*t)
        u=g*t*t
        mu=(X-Y)/(1-g)
        # Full circular average of a quadratic by four rotated directions.
        ref=u*sum(amplitude(phase(S,u,1-2*r,mu,k*mp.pi/2+mp.pi/13))[1] for k in range(4))/64
        result=mp.mpf(vals[j].str(35,radius=False))
        err=abs(result-ref)/(1+abs(ref))
        assert err<mp.mpf('1e-22'),(j,err,result,ref)
        rows.append(dict(chart=j,point=point,z=float(z),MCFM=mp.nstr(ref,32),cpp=mp.nstr(result,32),scaled=mp.nstr(err,6)))
        print(j,mp.nstr(err,6),flush=True)
    return rows

if __name__=='__main__':
    with ctx.workdps(55),mp.workdps(58):
        out=check('.5',['.41','.57','.73'],range(7))
        out+=check('.97',['.73','.84','.62'],[0,4,6])
        (ROOT/'results/v20ab_hss_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
