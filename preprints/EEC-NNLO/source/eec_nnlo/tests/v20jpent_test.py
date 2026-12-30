"""Exact regression checks for the pentagon reduction. Run from eec_nnlo."""
import sympy as s
from flint import fmpq as Q
from math import prod
from v20jpent_full import split,primitive,families,yields
from v20jpent_project import ratios,read,base
from v20jpent_check import syzygy
from v20jpent_join import subtotal
from v20jpent_r03 import proof
from v20jpent_sumlast import zerocut
from v20jpent_linear import audit

def check_faf():
    assert syzygy()
    d=read(base/'v20jpent.json')
    for e in [7,14]:
        ref=subtotal(e)
        for k in range(-6,2):
            assert not s.expand(ref[k]-s.sympify(d['E'][str(e)][str(k)]))
        for i,j in [('cut0','cut0kum'),('cut2','cut2gen')]:
            l,r=[read(base/f'v20jpent_{e}_{t}.json')for t in (i,j)]
            for k in map(str,range(-6,2)):
                assert not s.expand(s.sympify(l.get(k,0))-s.sympify(r.get(k,0)))
    assert d['total']['-3']=='-23/120'and d['total']['-2']=='62929/21600'
    assert all(t=='0'for v in read(base/'v20jpent_halves.json').values()for t in v)
    assert not any(read(base/'v20jpent_checkhalf.json'))
    assert max(y['err']for y in read(base/'v20jpent_tcheck.json')if y['b']==.0025)<2e-13

def check_divisions():
    assert len(families())==48
    n=0
    for c,E in families():
        n+=all(not primitive(c,E,j)[1]for j in range(3))
        for p,f,x,r,b in [(Q(1,3),Q(1,5),Q(2,7),Q(3,8),Q(2,9)),(Q(2,9),Q(4,9),Q(5,12),Q(1,8),Q(-1,11))]:
            y=1-x-r;z=(p,1-p-f,f,x,y,r,1-x,1-y,1-r)
            def at(key,w):
                return prod(a**k for a,k in zip(z,key))*w.u(b)/w.v(b)
            expected=sum(at(pw,w)for pw,nu,eta,w in yields(E,split(c,E)[0]))
            for j in range(3):
                M,R=primitive(c,E,j)
                A=5 if j==1 else 0
                B=4 if j==1 else 1
                assert not any(q[B]for q in M)
                value=sum(at(q,w)*(q[A]+(1,4,-2)[j]*b+int(j==1))for q,w in M.items())
                value+=sum(at(q,w)for q,w in R.items())
                assert value==expected,(c,E,j)
    assert n==15
    assert ratios()
    assert zerocut()==245
    for i in (0,3):proof(i)
def check_linear():
    for j,order in [(2,'dcYXha'),(0,'dXYhca')]:
        m=audit(j,order)
        assert m==read(base/'v20jpent_linear.json')[str(j)]
def check_endpoint():
    from v20jpent_finala import Integrals,Mat,partial,roots
    from v20rvjet_rat import gamma,reg,b
    from v20jpent_seed import split,recombine
    # b integral a^b (1+2 a)^(-3b) times powers of a and a+1/2.
    def beta(i,n):
        c=n+1 if not i else 1
        z,G=gamma(((c,1),(-n-1,2)),((c-1-n,3),))
        W=(z*b).series(6);v=reg(G)
        return [s.expand(sum(q*v[m]*(-s.log(2))**(k-j-m)/s.factorial(k-j-m)*s.Rational(1,2)**(n+1)
                      for j,q in W.items()for m in range(k-j+1)))for k in range(7)]
    I=Integrals.__new__(Integrals);I.n=1;I.cap=6
    I.M=[Mat([[a]])for a in (1,0,0,-3)];I.sum=Mat([[-2]])
    I.left=I.right=tuple({}for i in range(7));I.W={}
    for i in [0,3]:I.W[i]=[split(s.Matrix([v]))for v in beta(i,-1)]
    for i in [0,3]:
        for n in ([-5,-4,-3,-2,0,1,2,3]if not i else[-5,-4,-3,-2]):
            got=I.moment(i,n)
            assert all(not s.expand(recombine(t,1)[0]-u)for t,u in zip(got,beta(i,n))),(i,n)
    for p in [(2,-1,-3,0),(-1,3,-1,-1),(-2,1,0,4)]:
        a=Q(3,7)
        assert prod((a-r)**i for i,r in zip(p,roots))==sum((a-roots[j])**i*v for (j,i),v in partial(p).items())
if __name__=='__main__':
    check_faf()
    check_divisions()
    check_linear()
    check_endpoint()
    print('FAf, 48 divisions, color identities, angular zeros, both alphabets and endpoint recurrences passed.')

