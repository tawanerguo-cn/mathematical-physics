"""Deterministic lower-multiplicity terms of the full C moment."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20cmex import np,it,save,read,WORK,RESULTS,sys,os,time
from mpmath import mp
import nlo
it.area=WORK
it.libpath=WORK/('v20cmex_transfer'+('.dll'if os.name=='nt'else'.so'))


def exact3():
    return [24*mp.zeta(2)-33,54-48*mp.zeta(3)]


def project(m,n,power=4):
    file=RESULTS/f'v20cmex_transfer_{m}_{n}_{power}.json'
    if file.exists():return read(file)
    mp.dps=45
    x,w=np.polynomial.legendre.leggauss(m)
    x=(1+x)/2
    z=x**2/(x**2+(1-x)**2)
    weight=6*w*(z*(1-z))**2/(x*(1-x))
    U=np.array([it.moments(t,n,power)for t in z])
    V=np.array([it.hard(t,54,4)for t in z])
    E=np.array([float(-2*nlo.identical(mp.mpf(t)))for t in z])
    a=weight@U;tested=weight@V
    e3=np.array(list(map(float,exact3())))
    out=dict(order_z=m,order_four=n,power=power,four=a.tolist(),plain_nlo=weight@E,
             tree=e3.tolist(),tree_formula=['24*zeta(2)-33','54-48*zeta(3)'],tree_check=tested.tolist(),
             transfer={str(k):[a.tolist() for a in it.matching(a,e3,k)]for k in (8,12,44)})
    save(file,out)
    print('transfer',m,n,power,a,out['plain_nlo'],tested-e3,out['transfer']['12'],flush=True)
    return out


if __name__=='__main__':
    for arg in sys.argv[1:]:project(*map(int,arg.split(',')))
