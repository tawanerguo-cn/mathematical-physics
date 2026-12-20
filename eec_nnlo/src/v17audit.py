"""Checks against inclusive-pole prediction and direct numerical Euler quadrature."""
from v17corner import *
from v17star import audit
import v17check as independent
from mpmath import mp
from scipy.special import roots_legendre

def quad(A,angle,n):
    u,w=roots_legendre(n);u=(u.astype(np.longdouble)+1)/2;w=w.astype(np.longdouble)/2
    x=np.longdouble(angle)
    if x>.8:
        h=np.sqrt(1-x);v=h+(1-h)*u
        w=w*h/v**2;u=u/v
    a=u[:,None];b=u[None,:]
    out=Counter()
    for (c,i,j),P in A.items():
        val=0
        if x>.8:
            P=P.compose(1-r,1-t,1-z)
            R1,T1,Z1=1-a,1-b,1-x
        else:R1,T1,Z1=a,b,x
        for m,v in P.terms():
            k,l,h=map(int,m)
            val+=np.longdouble(int(v.p))/int(v.q)*R1**k*T1**l*Z1**h
        out[c]+=np.sum(val*w[:,None]*w[None,:]/(x*(1-x*a)**i*(1-x*a*b)**j))
    return out
def run():
    stars=audit()
    A=groupby(json.load(gzip.open(root/'results/v17beta.json.gz')))
    B,C=project()
    T={c:integrate(A,c)for c,_,_ in sorted(set((c,0,0)for c,i,j in A))}
    assert set(T)=={'FFF','FFA','FAA'}
    for c in ('FFf','FAf'):
        assert integrate(C,c)==0
        T[c]=-integrate(B,c)
    ref=independent.load('v17check')
    mom={}
    for c,y in T.items():
        i=ref['colors'].index(c);j=int(c.endswith('f'))
        assert not s.cancel(y-s.sympify(ref['angular'][i][j]))
        mom[c]=independent.moment(y)
        assert not s.expand(mom[c]-s.sympify(ref['C_parameter'][i][j]))
    sample={};mp.dps=65
    for angle,v in sorted(independent.load('v12angles')['points'].items()):
        x=mp.mpf(angle)
        def test(n):
            val=quad(A,angle,n);p=quad(B,angle,n);q=quad(C,angle,n)
            val.update({c:-(a+np.pi**2/6*q[c])for c,a in p.items()})
            return val
        low=test(36);high=test(112)
        row={}
        for c,y in T.items():
            a=independent.at(independent.evaluator(y),x)
            b=v['RR'][ref['colors'].index(c)][int(c.endswith('f'))]
            err=abs(float(a)-b)/(1+abs(b))
            def dev(q):return float(abs(mp.mpf(str(q))-a)/(1+abs(a)))
            assert max(err,dev(high[c]))<1.e-9,(angle,c,err,dev(high[c]))
            row[c]=dict(exact=mp.nstr(a,28),predicted=b,scaled_v12=err,scaled_GL36=dev(low[c]),scaled_GL112=dev(high[c]))
        sample[angle]=row
    worst={k:max(q[k]for v in sample.values()for q in v.values())for k in ('scaled_v12','scaled_GL36','scaled_GL112')}
    print(T,mom,worst)
    res=dict(scope='Direct raw RR. e^-4 in FFF FFA FAA, e^-3 in FFf FAf. e=epsilon, M=log(1-z). Other e^-4 absent. No finite C.',formula=T,C_parameter=mom,star=stars,sample=sample,worst=worst)
    (root/'results/v17audit.json').write_text(json.dumps(res,default=str,indent=1)+'\n')
if __name__=='__main__':run()
