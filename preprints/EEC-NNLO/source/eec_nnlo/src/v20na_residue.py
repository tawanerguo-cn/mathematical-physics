"""CDR-to-secondary-mass conversion for the non-singlet FAf in R-S-D."""
from v20angpoints import read,root,np,mp,projection,nlo0,project
import json
from functools import lru_cache
def tree(z,j,k=0):
    """4D hard L[(s_H)^j*(s_A)^k] at complex shifted exponents."""
    from v9dipole import P
    @lru_cache(None)
    def I(i,j,k):
        a=3+i+j;b=3+i+k;d=3+i+j
        return z**i*(1-z)**j*mp.beta(a,b)*mp.hyp2f1(d,a,a+b,z)
    out=0
    for (p,q,r),coef in zip(P,[2,1,1,0]):
        if not coef:continue
        U=p+j,q+k,r
        out+=coef*sum(I(*(U[l:]+U[:l]))for l in range(3))
    return out/2
def moment(i,j,b):
    x=i*b+1;y=j*b+1
    return mp.beta(x,y)-2*mp.beta(x+1,y+1)/(1+b)
def at(z,b):
    m=projection(z,-b)
    T=m((0,0,0));H=m((1,0,0));W=2*m((0,1,0));U=W-H
    g1=mp.exp(mp.euler*b)*mp.gamma(1+b)
    k=1/g1
    p=moment(1,1,b);q=moment(2,1,b)
    G=mp.beta(1+b,1+b)*(1+2*b)
    gluon=2*(G-1)/b+G/(1+2*b)*(-2+(1+b)/(2*(3+2*b)))
    old=k*(U+b*gluon*T)
    pstar=(2*k*p*old-(2*U-W)*p-W*q)/b
    d=2*g1**2*(2*tree(z,0,b)-tree(z,b))/3
    return [T,pstar,d]
def extract(z,n=22,radius='.018',dps=40):
    assert n%2==0
    with mp.workdps(dps):
        L=[]
        for i in range(n//2+1):
            b=mp.mpf(radius)*mp.expjpi(mp.mpf(2*i)/n)
            L.append((b,at(mp.mpf(z),b),1 if i in [0,n//2]else 2))
        return np.array([[float(mp.fsum(q*mp.re(v[j]/b**k)for b,v,q in L)/n)for k in range(4)]for j in range(3)])

def summary(z,archive=True,**kw):
    z=str(z)
    tab=read('v20angpoints')['points']
    if z in tab and archive:
        ref=tab[z];nlo=ref['nlo'][1];A=np.array(ref['hard'][4]);pole=np.array(ref['pole_nlo'][4])
    else:
        nlo=nlo0(z)[1];hard,_,_=project(z,withflags=False);A=hard[4];pole=A[:2]+[0,4*nlo/3]
    T,P,D=extract(z,**kw)
    P[1]+=4*nlo/3
    tau_m=2*(pole[0]-P[0])/T[0]
    tau_0=(2*(pole[1]-P[1])-T[1]*tau_m)/T[0]
    if z in tab and archive:
        rr=np.asarray(read('v20four')['points'][z]['raw'][7],float)
        coarse=rr[2:4]-np.array(tab[z]['old'][1][2:])
        p1=P[2]+4*coarse[1]/3-20*nlo/9
    else:p1=None
    shift=P[2]-A[2]+26*nlo/9
    roots=read('v20hard')['points']
    H3=float(roots[str(float(z))]['total'][4])if str(float(z)) in roots else None
    poles=[0,P[0],P[1]+T[1]*tau_m+T[0]*tau_0]
    return dict(z=z,hard_tree=T[:3].tolist(),pair=[*P[:2],p1],pair_star1=P[2],nlo=nlo,
                angular_hard=A.tolist(),pole=pole.tolist(),tau=[tau_m,tau_0],D=D.tolist(),P_minus_A=shift,H3=H3,
                nu_poles_R_minus_S_minus_D=poles)
if __name__=='__main__':
    import sys
    zz=sys.argv[1:]or [z for z in read('v20angpoints')['points']if z!='C']
    out={}
    for z in zz:
        val=summary(z)
        print(z,val,flush=True)
        out[z]=val
    if not sys.argv[1:]:
        (root/'results/v20na_residue.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
