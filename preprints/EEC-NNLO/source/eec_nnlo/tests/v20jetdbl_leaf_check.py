"""Independent hypergeometric and cancelling-numerator checks for the single mass."""
from v20jetdbl_leaf import *
import mpmath as mp

def numeric(p,b):
    return mp.fsum(mp.mpf(str(v.p))/int(v.q)*b**i for i,v in enumerate(p.coeffs()))
def radial():
    mp.mp.dps=42
    err=[];b=mp.mpf('.000125');h=1+b
    for x,r,s in [(2,3,4),(7,4,3)]:
        E=list(map(mp.mpf,[x,1,r,s,x+r,x+s,r+s,x+r+s,1+s,1+x+r+s]))
        P=(mp.mpf(x*s*(x+r+s))/(r*(x+s)**2))**b
        def G(x,r,s):
            t=mp.mpf(s*r)/((x+r)*(x+s))
            return (mp.mpf(x+r)/r)**(2*b)*b*mp.betainc(b,b,0,t)
        F=P,G(x,r,s),G(s,r,x),mp.gamma(h)**2/mp.gamma(1+2*b)
        for sw,k,a in product((False,True),(1,2,3),range(-3,3)):
            A=mp.mpf(x*(s+r)if sw else s*(x+r));B=mp.mpf(r*(x+s));q=mp.mpf(x*r if sw else s*r)
            z=q*q/(A*B)
            v=(A/B)**(h+a)*A**(-k)*mp.beta(h+a,k-h-a)*mp.hyp2f1(h+a,k-h-a,h,z)
            u=mp.fsum(F[i]*numeric(p,b)*mp.fprod(q**j for q,j in zip(E,m))for (i,m),p in scalar(k,a,sw).items())
            approx=u*mp.gamma(h)*mp.gamma(1-b)/b
            err.append(abs(approx/v-1))
    assert max(err)<mp.mpf('1.e-17'),max(err)
    return dict(samples=len(err),maximum=mp.nstr(max(err),9))

def toy():
    # The numerator A^k cancels k copies of A for k=0,1,2.
    base=(-2,-2,-1,0)
    ang5=((0,2),(0,3),(1,2),(1,3),(2,3))
    b=sy.Symbol('b')
    R=24*(1+2*b)/((1+b)*sy.rf(1+8*b,4))
    G=gamma_ratio((1,1,-2,2,2,2,2),(3,8),3)
    W=multiply(G,[sy.diff(R,b,j).subs(b,0)/factorial(j)for j in range(4)])
    for k in range(3):
        rows=defaultdict(list)
        for z in product((0,1,4),repeat=k):
            X=tuple(t+sum(j in ang5[u]for u in z) for j,t in enumerate(base))
            D=tuple(t+z.count(u)for u,t in enumerate((-1,0,0,-1,-1)))
            key=(13,)*k,tuple(i for i,j in enumerate(D)if j<0),()
            rows[key].append((0,X,D,Q(1),0))
        V=evaluate(rows)
        assert V==[0,0,0]+W,(V,W)
    return list(map(str,W))
if __name__=='__main__':
    out=dict(radial=radial(),mass_cancellation=toy())
    print(out)
    (results/'v20jetdbl_leaf_checks.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
