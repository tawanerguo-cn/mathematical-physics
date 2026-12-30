"""Integrated double-soft x same-parent triple-collinear overlap, b=-epsilon.
Common projected densities with a fixed-ratio extension and a mapped completion.
Not a standalone contribution to physical C."""
from v17joint import parts,mp,projection,series,pts,np,root,json,names,lru_cache
from v9dipole import angular
from v17joint_check import hard
@lru_cache(None)
def factors(b):
    k=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    h=1+b;B=mp.beta(h,h);Y=(1+2*b)*B
    g,p=parts(b)[1:3]
    P=(1+2*b)/b
    L,K,_=angular(b,True)
    gg,qq=(b*B)**2*L/8,(b*B)**2*K/4
    rawN=Y**2*P**-1*(2*P-2+h/(4*h+2))
    rawf=Y**2*P**-1*(1-1/(2*h+1))
    return k,Y,g,p,gg,qq,rawN,rawf
def evaluate(b,z,other=None):
    pr=projection(z,-b) if other is None else other
    T=pr((0,0,0));H=pr((1,0,0));A=pr((0,1,0))
    k,Y,g,p,G,V,rawN,rawf=factors(b)
    def cols(n,q):return [0,2*n*T,n*T,2*q*T,q*T]
    # Strip common F*k^2. Vectors below are per color inclusive of F.
    double=cols(Y**2+2*G,2*V)
    plain=cols(rawN,rawf)
    mapped=cols(mp.mpf('.5')+2*b*g,2*b*p)
    mapped[1]+=H;mapped[2]+=A-H/2
    simplex=cols(Y-Y**2,0)
    v=np.array([double,plain,mapped,simplex],object)
    return [k*k*t for t in v.flatten()]
def angle(z):
    mp.dps=40;Z=mp.mpf(str(z))
    f=lambda b:evaluate(b,Z)
    v=series(f,22,'.015');w=series(f,18,'.021')
    err=np.max(abs(w-v)/(1+abs(v)))
    A,B,C,S=v.reshape(4,5,5)
    T=float(projection(Z,mp.zero)((0,0,0)))
    check=max(abs((A-B)[:,0]/T-[0,-1,-.5,0,0]))
    check=max(check,max(abs((A-C)[:,0]/T-[0,1,.5,0,0])))
    a=series(lambda b:evaluate(b,Z,hard(z,148,b)),28,'.06')
    e=np.max(abs(a-v)/(1+abs(v)))
    print(z,err,check,e,flush=True)
    assert max(err,check,e)<3.e-9
    return dict(circle=float(err),leading=float(check),direct_scaled=float(e),born=T,
                RR_minus_HS=A.tolist(),plain_AP=B.tolist(),mapped_AP=C.tolist(),
                plain_joint=(A-B).tolist(),mapped_joint=(A-C).tolist(),transfer=(B-C).tolist(),
                simplex_shift=S.tolist())
if __name__=='__main__':
    rows={z:angle(z)for z in pts('v10match')}
    (root/'results/v18joint.json').write_text(json.dumps(dict(scope='Born, CDR overlap model only. b=-epsilon. S5/12, after sum over parent. No net shift of physical C.',powers=list(range(-4,1)),colors=names,points=rows),indent=1)+'\n')
