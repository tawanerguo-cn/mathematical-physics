"""Singly unresolved insertion on the full measured four-body cut, minus all
its soft and collinear projections onto the measured three-body cut."""
import numpy as np
from v10match import parts,projection,mp,cdr,root,json,names
from v11inclusive import tree,b,Z,V,T,s,pol,ratio
from functools import lru_cache
def pts(tag):
    return {float(k):v for k,v in json.loads((root/f'results/{tag}.json').read_text())['points'].items()}
def series(f,n=20,r='.019'):
    r=mp.mpf(r)
    vals=[(x,f(r*x),1 if i in [0,n//2] else 2)for i,x in enumerate(mp.expjpi(2*mp.mpf(j)/n)for j in range(n//2+1))]
    return np.array([[float(mp.fsum(w*mp.re(y[j]*x**(-k)) for x,y,w in vals)/(n*r**k)) for k in range(5)]for j in range(len(vals[0][1]))])
def mul(x,y):
    return np.array([sum(x[...,k-j]*y[...,j] for j in range(k+1))for k in range(5)]).T
def sh(x):
    return np.roll(x,1,axis=-1)*[0,1,1,1,1]
def constants(e):
    q,g,p,*_=parts(-e)
    k=mp.exp(mp.euler*e)/mp.gamma(1-e)
    return [k,k*q,k*g,k*p]
def hard(z,e):
    m=projection(z,e)
    y=m((1,0,0));a=m((0,1,0));l=m((0,0,0));v=m((2,0,0))
    k,q,g,p=constants(e)
    return [2*k*y-2*e*q*l,k*(2*a-y)-e*g*l,-e*p*l,l,y,v]
@lru_cache(None)
def aux():
    def val(p):
        return np.array([float(p.coeff(b,j).subs({Z:s.zeta(2),V:s.zeta(3),T:s.zeta(4)}))*(-1)**j for j in range(5)])
    return val(pol(ratio((),1)*tree())),val(pol(2*ratio((),1)**2*tree(1)))
def run():
    mp.dps=35
    k,q,g,p=series(constants)
    match=pts('v10match');ds=pts('v9dipole');grid=pts('v9cone_grid');W=pts('v11weight')
    nlo=pts('v4b_match')
    a0,a1=aux()
    out={}
    for z,r in W.items():
        b0,b1,b2,l,y,v=series(lambda e:hard(mp.mpf(str(z)),e))
        inner=np.array([2*np.array(ds[z]['independent'][c],float)+np.array(match[z]['colors'][c]['mixed'],float) for c in names])
        out[z]={}
        for i,(n,t) in enumerate(zip(sorted(r,key=int),('16','22'))):
            G,A,D,E=np.array(grid[z][t],float)
            m=nlo[z]
            # independent NLO input for leading terms and constant
            X,Y=[np.array(a,float) for a in m['gg']]
            Ed=np.array(m['tree4'][0],float)-X
            U=np.array(m['direct'],float)
            gg=G-b0;ga=A-b1;ff=D-b2
            soft=mul(np.array(r[n]),k)-inner
            cas=np.array([2*gg+4*E,2*gg+2*ga-2*E,2*ga,4*ff,ff*0])
            # in FFf: 4 quarks, in FAf: no external gluons
            err=np.max(abs(soft[:,2]-cas[:,2])/(1+abs(cas[:,2])))
            # for epsilon^-2 compare to NLO without using the quadrature for B4
            a=X[2]-b0[2];d=Y[2]-b1[2];u=U[2]-b2[2];h=Ed[2]
            chk=np.array([2*a+4*h,2*(a+d-h),2*d,4*u,0])
            direct=np.max(abs(soft[:,2]-chk)/(1+abs(l[0])))
            coll=-sh(np.array([mul(q,2*gg+4*E),mul(q,2*ga-2*E)+2*mul(g,gg),2*mul(g,ga),2*mul(p,gg)+4*mul(q,ff),2*mul(p,ga)]))
            rem=soft+coll
            # Auxiliary two-leg decay, hard gluon held fixed
            hard4=G-mul(a0,y)
            D4=mul(k,np.array(r[n][0]))-mul(a1,v)-sh(mul(q,2*hard4+4*E))
            print(z,n,'high',np.max(abs(rem[:,:2]))/(1+l[0]),'check',direct,'D',D4,'vs',2*(X[2]-mul(a0,y)[2])+4*h,flush=True)
            out[z][n]=dict(soft=soft.tolist(),collinear=coll.tolist(),residual=rem.tolist(),W0_NLO=chk.tolist(),casimir_error=direct,high=float(np.max(abs(rem[:,:2]))/(1+l[0])),auxiliary=D4.tolist(),auxiliary_check=2*(X[2]-mul(a0,y)[2])+4*h,H2=v.tolist())
    return dict(colors=names,powers=list(range(-4,1)),scope='Four-body residual only; finite part depends on integration scheme. High two residues exactly zero, raw mesh retained.',points=out)
if __name__=='__main__':
    (root/'results/v11residual.json').write_text(json.dumps(run(),indent=1)+'\n')
