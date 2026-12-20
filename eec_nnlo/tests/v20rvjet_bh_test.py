"""Cross-check angular Gauss insertions, flatness and the unit sub-block."""
from v20rvjet_bwsolve import *
from v20rvjet_bh import kernel_h
from v20rvjet_bq import kernel_q
from v20rvjet_bsix import kernel6
from v20rvjet_FAf_test import evaluate
from mpmath import mp

def test_conditional():
    with mp.workdps(56):
        b0=mp.mpf(3)/4
        u=mp.mpf('0.13');z=mp.mpf('0.54')
        m=u+z-2*u*z;D=4*u*(1-u)*z*(1-z)
        rules={h:mp.gauss_quadrature(100,'jacobi',b0+h-mp.mpf('.5'),b0+h-mp.mpf('.5')) for h in (0,-1)}
        for tag in ('v','z'):
            def moment(i,d,h,flag):
                def f(t0):
                    w=m+mp.sqrt(D)*t0
                    arg=w if tag=='v' else 1-1/w
                    H=-3*(mp.log1p(-arg)+arg+arg**2/2)/arg**3
                    return w**(3*b0+i)*(1-w)**(d+(tag=='z')*3*b0)*((H-1)if flag else 1)
                return D**h*mp.fsum(w*f(x)for x,w in zip(*rules[h]))/mp.beta(mp.mpf('.5'),b0+mp.mpf('.5'))
            V=[]
            for i,k,F in [(0,0,1),(-1,0,u-z),(0,-1,1-u-z)]:
                V.extend(F*moment(i,k,0,flag)for flag in range(2))
            for n in range(7):
                for flag in range(2):
                    got=mp.fsum(D**l*(u-z)**i*(1-u-z)**k*u**a*z**c*V[t]*evaluate(v,b0)
                            for (l,i,k),rows0 in gram(tag,n).items()
                            for (a,c,t),v in rows0[flag].items())
                    target=moment(n,0,-1,flag)
                    assert abs(got-target)<mp.mpf('1e-22'),(tag,n,flag,target-got)
def test_subspace():
    cases=[('v',1,0,[0,2,6,8,12]),('z',0,1,list(range(0,16,2))),
           ('r',1,0,[0,1,4,5,8]),('p',2,1,list(range(5))),('p',1,1,list(range(5)))]
    for mode,j,flip,bnew in cases:
        bold=([0,1,2,3,4,5,6,7],[0,1,3,4,6],[0,2,3,5,7])[j]
        Ref=kernel6(j,flip)
        Alt=kernel_h()if mode=='r'else kernel_q(j)if mode=='p'else kernel_w(mode)
        assert len(Ref)==len(Alt)==7
        dim=len(Alt[0])//12
        for l,(X,Y) in enumerate(zip(Ref,Alt)):
            for k in range(12):
                for a,c in zip(bold,bnew):
                    for i in range(4):
                        dh=X[k*32+a*4+i]-Y[k*dim+c*4+i]
                        assert not s.expand(dh),(mode,j,l,k,a,c,i,dh)
        print('embedded unit sector',mode,j,flush=True)
if __name__=='__main__':
    test_conditional()
    print('angular quadratures passed',flush=True)
    test_subspace()

