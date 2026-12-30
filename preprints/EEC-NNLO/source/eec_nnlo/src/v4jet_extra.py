"""Increase statistics for D=10 with tilted primary energies."""
from v4jet_eval import *
from scipy.special import betainc
def test():
    out=[]
    for z in [.1,.5,.9]:
        g=chk.direct(z,128,4)[0]/float(mb.ratio(4)[0])
        U=jet.spec_g(jet.select()[0])
        ref=[g*sum(float(v.subs(jet.h,4)) for k,v in U.items() if k[0]==tag) for tag in ('raw','ghost')]
        vals=[];a=9;b=15
        delta=1-(1-z)**.44
        for seed in range(32):
            X=qmc.Sobol(8,scramble=True,seed=87246+seed).random_base2(14).T
            t=chk.betaincinv(a,b,X[0])
            den=1-delta+delta*t
            X[0]=betainc(a,b,t/den)
            S,w=chk.sample(z,X,4)
            vals.append((raw(S,10)*(w*(1-delta)**b/den**(a+b))).mean(axis=1))
        val=np.mean(vals,axis=0);err=np.std(vals,axis=0,ddof=1)/np.sqrt(len(vals))
        r=dict(z=z,expected=ref,means=np.array(vals).tolist(),mean=list(val),se=list(err),pull=list((val-ref)/err))
        out.append(r)
        print(z,r['mean'],r['se'],r['pull'],flush=True)
        (ROOT/'results/v4jet_extra.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':test()
