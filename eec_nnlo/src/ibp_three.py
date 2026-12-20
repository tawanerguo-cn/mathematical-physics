"""The complete Born 3-parton antenna at finite epsilon and its a^3 coupling counterterm."""
import functools
import json
import mpmath as mp
import sympy as s
from ibp_de import OUT,three,z,e,direct_three


@functools.lru_cache(1)
def coeffs():
    return s.lambdify((z,e),three()['pair_coeff'],modules='mpmath')


def tree(z0,eps=0):
    """Returns (qqbar, qg) at finite epsilon, no CF, qg multiplicity one."""
    z0=mp.mpf(z0)
    eps=mp.mpmathify(eps)
    if not 0<z0<1: raise ValueError('0 < z < 1 required')
    with mp.extradps(12+int(-5*mp.log10(z0)-mp.log10(1-z0))):
        s0=1-2*eps
        t=mp.matrix([mp.beta(s0,s0)*mp.hyp2f1(k-2*eps,s0,2*s0,z0) for k in (0,1)])
        p=mp.exp(mp.euler*eps)/mp.gamma(1-eps)/(z0*(1-z0))**eps
        vals=coeffs()(z0,eps)*t*p
    return tuple(+x for x in vals)


def tree_epsilon(z0,order=2):
    """Coefficients [epsilon^j] A^(d) / CF for j from zero through order."""
    def full(eps):
        pp,qg=tree(z0,eps)
        return pp+2*qg
    return mp.taylor(full,mp.mpf('0'),order)


def counterterm(z0):
    """Stripped a^3 contribution from coupling renormalization of tree A only.
    Each tuple ordered as [eps^-2,eps^-1,eps^0]."""
    x=tree_epsilon(z0)
    sig={'CF CA^2':(mp.mpf(121)/36,-mp.mpf(17)/12),
         'CF CA TF nf':(-mp.mpf(22)/9,mp.mpf(5)/6),
         'CF^2 TF nf':(0,mp.mpf(1)/2),
         'CF (TF nf)^2':(mp.mpf(4)/9,0)}
    return {key:tuple(a*t+b*s for t,s in zip(x,[0]+x)) for key,(a,b) in sig.items()}


def main():
    mp.mp.dps=36
    cases={}
    for zz in ('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99'):
        m=counterterm(zz)
        x=tree_epsilon(zz)
        ep=mp.mpf('-0.1375')
        a=direct_three(zz,ep)
        b=tree(zz,ep)
        err=max(abs(u-w) for u,w in zip(a,b))
        assert err<mp.mpf('1e-28')
        cases[zz]={'A_over_CF_eps012':list(map(str,x)),
                   'UV_tree_counterterm_only':{k:list(map(str,v)) for k,v in m.items()},
                   'epsilon_direct_test':str(ep),'max_abs_err':str(err)}
        print(zz,mp.nstr(x[0],18),mp.nstr(x[1],18),mp.nstr(x[2],18),mp.nstr(err,5))
    (OUT/'ibp_three.json').write_text(json.dumps({'ordering':['eps^-2','eps^-1','eps^0'],'dps':mp.mp.dps,'points':cases},indent=2)+'\n')


if __name__=='__main__':
    main()
