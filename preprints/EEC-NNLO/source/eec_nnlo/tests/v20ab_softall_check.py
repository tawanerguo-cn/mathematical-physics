"""Independent direct evaluation in the Born energies and mass, with endpoint subtraction.

This comparison does not use the reduction of 1/[(1-x)(1-y)] or the
Chebyshev-Mellin recurrence.
"""
from v20ab_softall import *
import numpy as np
from scipy.special import roots_legendre,spence
def reference(z,n):
    x,w=roots_legendre(n)
    t=(x.astype(np.longdouble)+1)/2
    w=w.astype(np.longdouble)/2
    def uv(t):return t**3*(10-15*t+6*t*t)
    a=uv(t)
    b=uv(1-t)
    weight=w*30*t*t*(1-t)**2
    e=1-np.longdouble(z)
    h0=b+e*a
    A=b;B=e*a/h0
    W=z*a*b/h0
    l0=np.log(W)
    xi0=l0+np.log(z/e)
    # Born PP, m -> 0. Split the nonnegative tensor into three terms.
    src=(a*b)**3/(3*h0**4)
    p,q,v=src*e/A**2,src*e/B**2,src*2*z/(A*B)
    pref=p+q+v
    c=xi0**2-4*l0*l0+6*l0-6+np.pi**2/3
    pole=[8*weight@pref,-4*weight@(pref*xi0),weight@(pref*c)]
    # x=a(1-m), y=b(1-m)/[1-z a(1-m)].
    m=a[:,None]
    l=np.log(m)
    logh=np.log1p(z*a*m/h0)
    u=np.log(b[:,None])
    i=np.log1p(a*m/b)
    j=np.log1p((b+z*a)*m/(e*a))-logh
    lW=2*u-logh
    lxi=lW-np.log1p(z*m/e)
    g=7*u-4*logh
    d=p*np.expm1(g-2*i)+q*np.expm1(g-2*j)+v*np.expm1(g+np.log1p(m)-i-j)
    Z=z*m/(e+z*m)
    Li=spence(np.asarray(1-Z,dtype=float))
    near=np.where(Z[:,0]<.02)[0]
    x=Z[near];Li[near]=sum(x**k/(k*k) for k in range(1,12))
    delta=-Li+np.log(Z)*np.log1p(z*m/e)
    base=4*l*l+4*l*xi0+c
    diff=lxi*(2*xi0+4*l+lxi)+lW*(6-8*l0-4*lW)+2*delta
    val=(weight/a)@((d*base+(pref+d)*diff)@weight)
    return np.array([*pole,val],float)
def check():
    out=[]
    for row in json.loads((ROOT/'results/v20ab_softall.json').read_text(encoding='utf-8')):
        z=row['z']
        a=reference(z,176);b=reference(z,292)
        y=np.array([float(arb(u)) for u in row['laurent']])
        d=max(abs(y-b)/(1+abs(y)))
        print(z,y,b,d,flush=True)
        out.append(dict(z=z,GL176=a.tolist(),GL292=b.tolist(),scaled=float(d)))
    (ROOT/'results/v20ab_softall_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    assert max(t['scaled'] for t in out)<2e-8
if __name__=='__main__':check()
