"""Independent four-body geometry checks, and exact momentum-conservation tests."""
import json
import numpy as np
from scipy.special import roots_legendre
from v20vvrest_inv import invariant,elementary,evaluate,mp,Q
from v20vvrest import RES

def grid(z,n):
    x,w=roots_legendre(n)
    u=(x+1)/2;w=w/2
    x,r,t,a=np.ix_(u,u,u,np.pi*(np.arange(12)+.5)/12)
    y=(1-x)*r/(1-z*x)
    p=(1-x)*(1-r)
    s=z*x*y
    A=x-s;B=y-s
    h=z*p/((1-z*x)*(1-z*y))
    v=h+t-2*h*t+2*np.sqrt(h*(1-h)*t*(1-t))*np.cos(a)
    W=w[:,None,None,None]*w[None,:,None,None]*w[None,None,:,None]*(x*y)**2*(1-x)/(24*(1-z*x))
    S=s,A*t,A*(1-t),B*v,B*(1-v),p
    def integ(e):
        r=W
        for i,g in zip(e,S):
            if i:r=r*g**i
        return float(np.sum(np.broadcast_to(r,(n,n,n,12))))
    return integ

def run():
    mp.dps=60
    rows=[(0,0,0,0,0,0),(2,0,0,0,0,1),(0,2,3,1,1,0),(1,1,1,1,1,1),
         (2,1,2,3,2,0),(1,0,1,4,1,0),(1,3,2,2,3,1),(2,5,2,5,2,2)]
    out={}
    for z in (Q(1,4),Q(1,2),Q(3,4)):
        low=grid(float(z),18);high=grid(float(z),28)
        entries=[]
        for e in rows:
            a,b=invariant(z,e)
            # sum_{i<j} s_ij=1 and both pair-exchange symmetries.
            raised=[invariant(z,tuple(x+int(i==j)for j,x in enumerate(e)))for i in range(6)]
            assert (a,b)==tuple(sum(x)for x in zip(*raised))
            p,c,d,f,g,q=e
            assert (a,b)==invariant(z,(p,d,c,g,f,q))==invariant(z,(p,f,g,c,d,q))
            x=elementary(z,e,55);y=evaluate(str(z),e,55)
            assert abs(x-y)<mp.mpf('1.e-48')*x
            ref=high(e)
            rel=float(abs((x-ref)/x))
            assert rel<3.e-8,(z,e,x,ref)
            entries.append(dict(powers=e,r=str(a),l=str(b),value=mp.nstr(x,34),
                beta_hyp_rel=mp.nstr(abs((x-y)/x),8),grid_low_rel=float(abs((x-low(e))/x)),grid_high_rel=rel))
        out[str(z)]=entries
    result=dict(scope='One EEC pair 12, Born normalization, matrix element replaced by an invariant monomial. Exact r+l*log(1-z). Checks against hypergeometric form and a normalized isotropic recoil grid.',
         order=['12','13','14','23','24','34'],angles=out,symmetries=['exchange 1 and 2','exchange 3 and 4','sum s_ij=1'])
    print(max(v['grid_high_rel']for rows in out.values()for v in rows),flush=True)
    (RES/'v20vvrest_invariants.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
