"""Partition all double-soft Sudakov boxes by endpoint. Same-parent and
different-parent terms and the exact change from TC total limits at eta=1."""
from v9dipole import mp,projection,cdr,angular,names,root,json
from v10forest import overlaps
from itertools import combinations
import sympy as sp
def test():
    x,y,z=sp.symbols('x y z')
    assert sp.expand((x+y)**2+(x+z)**2+(y+z)**2-(x+y+z)**2-x*x-y*y-z*z)==0
    # Direct integration on the two simplices and oriented boxes in a convergent dimension.
    from scipy.integrate import quad
    from scipy.special import beta
    rows=[]
    for b in (.72,1.3,2.2):
        tri=quad(lambda u:u**(b-1)*quad(lambda v:v**(b-1),0,1-u,epsabs=1.e-12)[0],0,1,epsabs=1.e-12,epsrel=1.e-12)[0]
        assert abs(tri-beta(b,b)/(2*b))<1.e-10
        for H,r in ((.22,.7),(.37,1),(.41,2.3)):
            for a in (b,2*b):
                v=quad(lambda u:u**(a-1)*quad(lambda w:w**(a-1),0,H*min(1,r*u),epsabs=1.e-12)[0],0,1,points=[min(1,1/r)],epsabs=1.e-12,epsrel=1.e-12)[0]
                phi=lambda t: t**a/2 if t<=1 else 1-t**(-a)/2
                ref=H**a*phi(r)/a**2
                assert abs(phi(r)+phi(1/r)-1)<1.e-14 and abs(v-ref)<1e-10
                rows.append([b,H,r,a,v,ref])
    return rows
def kernel(z,b):
    m=projection(z,-b)
    l=m((0,0,0))
    u=m((2,0,0));v=m((0,2,0));d=m((1,1,0));p=m((0,1,1))
    c=cdr(-b)**2;B=mp.beta(1+b,1+b)
    full=[2*u,4*d-2*u,u/2+v+p-2*d,0,0]
    diagonal=[2*u,-2*u,u/2+v,0,0]
    L,K,_=angular(b,True)
    connected=[0,2*u,(2*v-u),0,0]
    fermion=[0,0,0,2*u,2*v-u]
    vals=[]
    for i,key in enumerate(names):
        same=c*(full[i]+diagonal[i])/(4*B*B)
        different=c*(3*full[i]-diagonal[i])/(4*B*B)
        same+=c*b*b*(L*connected[i]+2*K*fermion[i])/8
        tc=sum(w*overlaps(key+'_'+a,b)[0] for w,a in [(2,'Q'),(1,'G')] if key+'_'+a in ('FFF_Q','FFA_Q','FAA_G','FFf_Q','FFf_G','FAf_G'))*l
        vals.extend((same,different,tc,same-tc))
    return vals
def coeff(z,n,r):
    vals=[]
    for j in range(n//2+1):
        x=mp.expjpi(2*mp.mpf(j)/n)
        vals.append((x,kernel(z,-r*x),1 if j in (0,n//2) else 2))
    return [[mp.fsum(t*mp.re(x**(-k)*w[i]) for x,w,t in vals)/(n*r**k) for k in range(5)] for i in range(20)]
def run():
    mp.dps=44
    tags=['same','different','tc_ds','same_minus_tc_ds']
    ds=json.loads((root/'results/v9dipole.json').read_text())['points']
    out={}
    for key,ref in ds.items():
        a=coeff(mp.mpf(key),18,mp.mpf('.015'));b=coeff(mp.mpf(key),24,mp.mpf('.02'))
        change=max(abs(v-w)/(1+abs(w)) for q,p in zip(a,b) for v,w in zip(q,p))
        error=max(abs(y+z-mp.mpf(x))/(1+abs(mp.mpf(x))) for i,k in enumerate(names) for x,y,z in zip(ref['total'][k],b[4*i],b[4*i+1]))
        print(key,mp.nstr(change,5),mp.nstr(error,5),flush=True)
        assert change<mp.mpf('1e-16') and error<mp.mpf('1e-20')
        out[key]=dict(change=str(change),closure=str(error),colors={k:{tag:[mp.nstr(v,21) for v in b[4*i+j]] for j,tag in enumerate(tags)} for i,k in enumerate(names)})
    return dict(scope='Double soft only. Same and different refer to partitions of the integration domain. No physical RR finite part.',powers=list(range(-4,1)),quadrature=test(),points=out)
if __name__=='__main__':
    (root/'results/v10boundary.json').write_text(json.dumps(run(),indent=1)+'\n')
