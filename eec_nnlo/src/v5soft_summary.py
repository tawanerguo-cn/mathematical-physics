"""Combine double-soft radial shells. Never extend another sector's cutoff."""
from v5join import raw, meanerr, R
import numpy as np,json
from scipy.special import roots_legendre
def norm(power):
    # Before the 6 mixed inequalities. Hard Dalitz area exactly integrated.
    x,w=roots_legendre(96)
    m=10.**(-power)*(.55+.45*x)[:,None]
    u=(1+x)/2
    v=np.exp(np.log(.03)*u*u)
    t=np.sqrt(m/v)
    M=1-2*t+m
    x0=np.maximum(2*m/M,t*v/(1-t+t*np.sqrt(1-v)))
    weight=2*t**2*np.sqrt(1-v)*M/v*((1-x0*x0)/2-2*m/M*(1-x0))
    return .45*10.**(-power)*w@weight@(-np.log(.03)*u*v*w)
def all_data():
    obj={'order':['I0','I1','I2','z.01','z.5','z.99','fraction','cut_volume','volume'],
        'definition':'Wide soft pair only, s34=min, s34/(E3+E4)^2 >= .03, 10^(-j-1)<s34<=10^(-j), same D5 counterevents. Probe h=1.'}
    for tag,name,n in [('main','soft_130126_14_1_0',20),('paired64','soft_130126_14_0_0',8),('alternate','soft_140126_14_1_1',10)]:
        rows=raw(name)
        assert len(rows)==n
        table=obj[tag]={}
        y=np.array([r['mean'] for r in rows])
        y0,s=meanerr(y)
        target=np.array([norm(6+j) for j in range(y.shape[1])])
        table.update(avg=y0.tolist(),se=s.tolist(),N=n,max_error=max(r['err'] for r in rows),
          phase=target.tolist(),phase_pulls=((y0[:,-1]-target)/s[:,-1]).tolist(),
          max_event_over_all=(np.array([r['peak'] for r in rows]).max(0)/n).tolist())
        if tag=='main':
            base=y
            u,ds=meanerr(y[:,2:,:6].sum(axis=1))
            table.update(m_1em14_to_1em8=u.tolist(),stat_sum=ds.tolist())
        if tag=='paired64':
            dif=y-base[:len(y)]
            table.update(max_shift_I0=np.abs(dif[:,:,0]).max(axis=0).tolist())
    return obj
if __name__=='__main__':
    d=all_data()
    (R/'v5soft.json').write_text(json.dumps(d,indent=1)+'\n')
    for k in ['main','paired64','alternate']:print(k,d[k]['max_error'],np.round(d[k]['phase_pulls'],3))
    print('paired precision',d['paired64']['max_shift_I0'])
    print(d['main']['m_1em14_to_1em8'],d['main']['stat_sum'])
    print(np.array(d['main']['max_event_over_all'])[:,0])
