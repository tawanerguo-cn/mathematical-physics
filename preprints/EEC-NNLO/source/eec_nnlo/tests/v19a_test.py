"""Independent tests for low-cut proposal reversibility and finite-control accounting."""
from v19a import np,ROOT,CUT,qmc,sample,json
from v19a_rate import check
from v19a_report import run
import sys
def slow():
    from v18a import sample as old
    x=qmc.Sobol(9,bits=52,seed=19111).random_base2(12)
    y=x.copy()
    a=x[:,0];m=a<.2
    sel=m| (a>=.6)
    y[m,0]=a[m]*1.25
    u=((1e-9+(1-1e-9)*x[m,3]**3)-1e-6)/(1-1e-6)
    keep=~m;keep[m]=u>.0001
    y[m,3]=np.cbrt(np.maximum(0,u))
    for l,h in [(.2,.6),(.6,.8),(.8,1.)]:
        k=(l<=a)&(a<h)
        y[k,0]=.25+.75*(a[k]-l)/(h-l)
        for i in (1,2,3,4,6,7):
            if l==.8 or l==.6 and i>=3:y[k,i]**=2
    current=sample(x);legacy=old(y,True)
    keep&=(legacy[:,0]>CUT[0])&(current[:,0]>CUT[0])
    assert np.max(abs(legacy[keep,0]-current[keep,0]))<1e-11
    def terms(q):return q[keep,2:]/q[keep,1:2]
    A=terms(current);B=terms(legacy)
    delta=np.max(abs(A-B),axis=1)/(1+np.max(abs(A)+abs(B),axis=1))
    print('matched',keep.sum(),np.max(delta),np.quantile(delta,.99))
    assert np.max(delta)<1.e-5
    obj=dict(matched=int(keep.sum()),max_scaled=float(np.max(delta)),q99=float(np.quantile(delta,.99)))
    (ROOT/'results/v19a_test.json').write_text(json.dumps(obj)+'\n')
def quick():
    D=check()
    get=lambda n:json.loads((ROOT/f'results/{n}.json').read_text())
    assert D['strict_margins']==get('v19a_rate')['strict_margins']
    A=np.array(get('v19a')['values'])
    assert np.allclose(A[:,:,0]+A[:,:,1],A[:,:,2])
    assert get('v19a_test')['max_scaled']<1e-5
    R=run();old=get('v19a_report')
    for k in R:
        if k!='columns':assert np.allclose(old[k],R[k])
    print('v19a ten-edge bias and common-cut replicas pass')
if __name__=='__main__':
    if '--full' in sys.argv:slow()
    quick()
