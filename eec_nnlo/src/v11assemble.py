"""Integrated Abelian antenna transfer through its finite coefficient."""
from v11fff import terms
from v11residual import *
from v5cp import At40,C40,A,At31,e,p,u
def calc():
    def numeric(x,j):
        return np.array([float(x.expand().coeff(e,l).subs({p:s.pi**2,u:s.zeta(3)}))for l in range(j,j+5)])
    rr=numeric(2*At40(0)+8*C40(0),-4)
    r,v=terms()
    assert np.max(abs(rr[:4]-r))<1e-11
    v2=-2/e**2-3/e-8+7*p/6+e*(-16+7*p/4+14*u/3)
    assert np.max(abs(numeric(4*At31(0)+2*A(0)*v2,-4)[:4]-v))<1e-11
    mp.dps=34
    k=series(constants)[0]
    R=aux()[0]
    assert max(abs(R-numeric(2*A(0),-2)))<1e-11
    power=pts('v11power');raw=pts('v11weight');a=pts('v11residual');m=pts('v10match')
    out={}
    for z,t in pts('v11fff').items():
        L=np.array(a[z]['21']['H2'])
        tr=np.convolve(rr,L)[:5]
        W=np.array(power[z]['one'])
        # strip k and multiply by r/2. W starts at eps^0 by analytic subtraction.
        W[:2]=0;W[2]=t['four_body_transfer'][2]
        Rk=np.array([1,1.5,R[2]/2-k[2],0,0])
        insert=mul(W,Rk)
        rrct=tr+insert
        assert abs(rrct[3]-t['RR'][3])<2.e-9
        model=np.array(a[z]['21']['residual'][0])+np.array(m[z]['colors']['FFF']['extension'],float)
        # projection of the exact discrepancy (model minus matched)
        T0,T1=map(float,L[:2])
        def check(e0):
            P=projection(mp.mpf(str(z)),e0)
            return [P((0,0,0)),P((1,0,0))]
        M,N=series(check)
        z2=float(mp.zeta(2));z3=float(mp.zeta(3))
        d2=5-4*z2
        delta=[0.,0.,d2*T0,d2*M[1]+(57/2-6*z2-24*z3)*T0+(8*z2-5)*(M[1]-N[1])]
        diff=model[:4]-np.array(t['RR'])-delta
        print(z,rrct[-1],delta,diff,flush=True)
        out[z]=dict(three=tr.tolist(),transfer=insert.tolist(),integrated_RR=rrct.tolist(),model_minus_matched=delta,mesh_error_proxy=diff.tolist())
    return dict(powers=list(range(-4,1)),scope='FFF only. Finite coefficient of the integrated auxiliary RR terms, excluding subtracted real remainder.',points=out)
if __name__=='__main__':
    (root/'results/v11assemble.json').write_text(json.dumps(calc(),indent=1)+'\n')
