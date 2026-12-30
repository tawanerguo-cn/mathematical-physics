"""Cross-check exact ray reduction against direct one-dimensional integration."""
from mpmath import mp
from v20np5fa_ray import moments,gaussian

def test_moments():
    with mp.workdps(70):
        a=mp.mpf('3.75')
        h=(a-1)/(a+1)
        y=[mp.mpf('-.8')]*3+[mp.zero]*2+[h]*4+[mp.mpf('.71')]
        for typ,b in [('unit',1),('log',1),('log1p',1),('log1p',a)]:
            val=moments(y,8,typ,b)
            def fn(x):
                r=(1+x)/(1-x)
                w=1 if typ=='unit'else mp.log(r)if typ=='log'else mp.log1p(r*b)
                return w/mp.fprod(1+t*x for t in y)
            for k in (0,5,8):
                want=mp.quad(lambda t:fn(t)*t**k,[-1,0,1])
                assert abs(val[k]-want)<mp.mpf('1e-48'),(typ,k,val[k],want)

def test_quadrature():
    with mp.workdps(90):
        y=[mp.zero]*6+[mp.mpf('.74')]*5+[mp.mpf('.9'),mp.mpf('-.9991')]
        x,w=gaussian(y)
        assert len(x)==6
        assert min(w)>0
        mu=moments(y,11)
        for k in range(12):
            exact=mp.fsum(u*t**k/mp.fprod(1+v*t for v in y)for t,u in zip(x,w))
            assert abs(exact-mu[k])<mp.mpf('1e-65')

if __name__=='__main__':test_moments();test_quadrature()
