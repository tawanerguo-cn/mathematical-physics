"""Check exact disks for synthetic and genuine source terms, and record outer-only tail certificates."""
from v20rconv_w import *
from v20horn import Block
from v20rconv import Germ
from v20kernel import results
from flint import arb_series as S
import json

def kernel_check(mode,z0=Q(1,2)):
    # Two directions with a nontrivial signed numerator and one endpoint pole.
    q=lambda x:{(0,):Q(x)}
    B=Block('UV',0,z0,(0,),(2,),(1,0,0,4),(2,0,0,2),
            [q(1),q(1),q(1),q(3)],[q(5)],Poly([2,1])).check()
    A=Map(B,q(1),{0:q(-2)},mode)
    ctx.cap=20
    n=65
    w=Q(1,5)
    y=enclose(A,w,n,0,1)
    # Integral dt/t*t^(2b) is 1/(2b). Multiply by the required analytic powers.
    W=arb(w)
    u=2*W/(1+W*W)
    b=S([0,1],prec=3)
    L=(3+2*b).lgamma()-(1+b).lgamma()-(3+3*b).lgamma()-2*arb.const_euler()*b
    G=L.exp()/(2*(1+b))*(arb(z0*(1-z0)).log()*b).exp()
    c=(2+b)*(5+2*u)/2*(-(4+2*b)*(3-u).log()).exp()*G
    if mode=='angle':c*=(b*(1-u*u).log()).exp()*(1-(1-2*arb(z0))*u)**3
    else:c*=((3+2*b)*(1-u).log()).exp()
    assert y.overlaps(c[2]),(mode,y,c[2])
    assert y.rad()<arb('1e-19')
    return dict(mode=mode,z0=str(z0),n=n,coefficient=str(y),reference=str(c[2]))

def point(B,t,v,b):
    return B.at(t,b,v)
def compare(cut,idx,sector,termidx,mode):
    """At one point in each simplex verify the full coefficient recurrence against direct derivatives."""
    A=block(cut,idx,sector,termidx,mode)
    B=A.B
    vals=[Q(i+1,2*i+3)for i in range(B.dim)]
    def ev(p):return sum(s*prod(q**m for q,m in zip(vals,h))for h,s in p.items())
    def factor(B,b):
        return B.factor(b)*prod(ev(h)for h in B.numer)/prod(ev(h)**d for h,d in zip(B.P,B.power))
    b=Q(1,31)
    C=factor(B,b);d=B.power[3]+B.rate[3]*b
    h=A.R
    q=ev(h)/ev(B.P[3])
    # Reference via multiplying the denominator and the affine numerator factors.
    den=[Q(1)]
    for j in range(1,7):den.append(den[-1]*(d+j-1)*q/j)
    for i,r in A.signs.items():
        z=ev(r)/ev(B.numer[i])
        den=[t-(den[j-1]*z if j else 0)for j,t in enumerate(den)]
    errors=[]
    for i in range(4):
        # Integer exponents suffice: all noninteger powers are common.
        v=sum(factor(G,b)for G in A.terms(i))
        assert v==C*den[i],(cut,mode,i,v,C*den[i])
        errors.append(str(v-C*den[i]))
    K=1 if cut=='UV' else 0
    w=Q(1,3)
    c,h=A.estimate(K)
    e=A.tail(w,160,K)
    return dict(mode=mode,sector=sector,order=K,C=str(c),H=h,angle_or_x='z=4/5'if mode=='angle'else 'x=4',N=160,
                outer_truncation_bound=str(e),moment_identity=errors)
def local(cut,j):
    f,V=mfamily(cut,0)
    U=V[f.cones(V)[j]]
    C,w=geom(f,U)
    B=C.block(term(f,0))
    Z=Germ(B,w)
    x=Z.radius/4
    k=int(cut=='UV')
    return dict(cone=j,w=w,a=B.a,s=B.slope,L=Z.L,rad=str(Z.rad),radius=str(Z.radius),point=str(x),
                N=160,b_order=k,outer_truncation_E=str(Z.tail(160,x,k)),outer_truncation_f=str(Z.local_tail(160,x,k)))
def run():
    ctx.prec=160;ctx.cap=16
    data=dict(synthetic=[kernel_check(mode)for mode in ['angle','fixed']]+[kernel_check('angle',Q(1,9))],physical=[])
    for cut,sector in (('UV',5),('RR',9),('RV',14)):
        H=dict(cut=cut,family=0,term=0,local=local(cut,sector),
               continuation=[compare(cut,0,j,0,mode)for j,mode in [(0,'angle'),(sector,'fixed')]])
        print(H,flush=True);data['physical'].append(H)
    (results/'v20rconv_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

