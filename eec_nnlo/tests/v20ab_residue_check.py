"""Exact cancellations at nonmass faces of the PS, SS and GP charts."""
from v20ab_proj import *
from v20ab_stablemix import load
from v20ab_pptensor import tables
from flint import fmpz_mpoly_ctx
def gp():
    D=fmpz_mpoly_ctx.get(('T','H'))
    T,H0=D.gens()
    _,raw=tables()
    for j in (0,1):
        def col(k,a):
            f=raw['pg'+k+'2'+str(j)]
            assert int(f[:,0].min())==a
            return D.from_dict({tuple(map(int,y[1:3])):int(y[3]) for y in f if y[0]==a})
        K=1+T
        tau,S0=(1,T) if j else (T,1)
        assert not col('L53',2)+col('L54',0)*K**5*S0*tau**2*((2*K-tau)*H0+tau)**2
    return 2
def res(v):
    p=C.gens()[:3]+(ZERO,)
    a=v*x
    n,d=a.n.compose(*p),a.d.compose(*p)
    assert d
    return F(n,d)
def mixed():
    count=0
    for k in ('qs','qp','gp'):
        p={name:res(v*x**2 if k=='gp' else v) for name,v in load(k).items()}
        if k=='gp':
            assert not (p['L23']+p['L24']).n and not (p['L26']+p['L27']).n
            assert all(not v.n for name,v in p.items() if not name.startswith('L'))
            count+=3
        else:
            b0=sum(c*d for c,d in zip(ker.born(S,A,B,u),spin(k=='qp')))
            assert not (S*p['const']+3*b0).n
            assert not (p['L24']-p['S4']/(1-A-u)).n
            assert not (p['L26']+p['S6']/B).n
            assert not p['J4161'].n
            count+=4
    return count
if __name__=='__main__':print('GP',gp(),'SS/PS',mixed())
