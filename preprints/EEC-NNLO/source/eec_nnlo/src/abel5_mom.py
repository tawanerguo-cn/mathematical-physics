"""Exact inclusive and EEC moments of polynomial-regulated qqbar ggg, L=1 J=1,2."""
from abel5_poly import *
from phase_mom3 import comb,beta,factorial,rat
from flint import fmpq
@lru_cache(None)
def H(k,d=1):return sum(F(1,i**d) for i in range(1,k+1))
@lru_cache(None)
def angular(e,l,r):
    # integrate z^e 2F1(l,l;r;z) from the rational term in the n expansion
    k=e+1
    assert 1<=k<=l and r>=2*l+1
    pref=F(factorial(r-1),factorial(l-1)**2)
    simple=F(0);a=F(0);b=F(0)
    for j in range(l,r):
        c=pref*prod(i-j for i in range(1,l))/prod(i-j for i in range(l,r) if i!=j)
        if k==j:
            d=c*(sum(F(1,i-j) for i in range(1,l))-sum(F(1,i-j) for i in range(l,r) if i!=j))
            a-=c*H(j-1,2);b+=c
        else:d=c/(k-j)
        simple+=d;a-=d*H(j-1)
    assert not simple
    return a,b
@lru_cache(None)
def phase(g,a,b,m):
    # g=x*t, a=x*(1-t), b=(1-x)*u, m=(1-x)*(1-u), 0<t<u<1
    return beta(g+a+2,b+m+2)*sum(F((-1)**j*comb(b,j),m+j+1)*beta(g+1,a+m+j+2) for j in range(b+1))
def inc(P):
    r=reduce_pair(P,5,0,1)
    return sum(v*phase(*map(int,k)) for k,v in r.to_dict().items())
def printable(a,b):
    return dict(rational=str(a),zeta2=str(b),value=mp.nstr(rat(a)+rat(b)*mp.zeta(2),32))
def run():
    mp.dps=60
    data={}
    for J in (1,2):
        t=json.loads((ROOT/f'results/abel5_angles1{J}.json').read_text())
        m=inc(poly(1,J))
        val={};tot=[[F(0),F(0)] for _ in range(3)]
        for key in ['QQ','QG','GG']:
            moments=[]
            for i in range(3):
                a=b=F(0)
                for (e,l,r),x in read(t[key]).items():
                    u,v=angular(e+i,l,r)
                    a+=x*u;b+=x*v
                tot[i][0]+=a;tot[i][1]+=b
                moments.append(printable(a,b))
            val[key]=moments
        assert tot[1]==[m/2,0],(tot,m)
        val['total']=[printable(*u) for u in tot]
        val['inclusive']=printable(m,F(0))
        val['z_one_minus_z']=printable(tot[1][0]-tot[2][0],-tot[2][1])
        print(J,'inclusive',m,'first exact equality',2*tot[1][0]==m,'z(1-z)',val['z_one_minus_z'],flush=True)
        data[f'1{J}']=val
    (ROOT/'results/abel5_moments.json').write_text(json.dumps(dict(columns=['1','z','z^2'],note='Polynomial regulators only, zeroth moment excludes contact at z=0',data=data),indent=1)+'\n')
if __name__=='__main__':run()
