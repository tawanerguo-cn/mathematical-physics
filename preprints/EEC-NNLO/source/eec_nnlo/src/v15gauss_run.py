"""One integrated tensor row. Born CDR, one measured pair only."""
from v15gauss_check import *
def norm(b):
    return (mp.exp(mp.euler*(1-b))*mp.gamma(b)/mp.gamma(2*b))**3/b
def common(b):
    a=4*b-1;d=2*b+1
    base=mp.beta(b-2,b)*mp.beta(2*b-4,b-2)*mp.beta(2,2*b-1)*mp.beta(2,3*b-3)*mp.beta(2,2*b)
    return base*pref(mp.one,b)*norm(b)*mp.beta(a,d)
def analytic(z,b,moment=False):
    d=2*b+1
    def kernel(j):
        if moment:
            return 6*mp.beta(b+j+1,b+1)*mp.hyper([d+j,d+j,b+j+1],[6*b+j,2*b+j+2],1)
        return (z*(1-z))**(b-1)*z**j*mp.hyp2f1(d+j,d+j,6*b+j,z)
    return common(b)*sum(v(b)*mp.rf(d,j)/mp.rf(6*b,j)*kernel(j) for (_,j),v in compact())
def coef(z,n,r,alt=False):
    xs=[mp.mpf(r)*mp.expjpi(mp.mpf(2*i)/n)for i in range(n)]
    vals=[(norm(1-x)*fast(z,1-x) if alt else analytic(z,1-x)) for x in xs]
    return [mp.fsum(x**(-j)*v for x,v in zip(xs,vals)).real/n for j in range(-4,1)]
def run():
    mp.dps=45
    from v8trace import rrblocks,C
    c,w,E,P=next(rrblocks('RRg'))
    _,a,d,i,j,k,l,m,n,o=C.gens()
    assert c=='FFF' and w*128==1 and E==(5,5,13,13,18,18) and P==128*a*l*((a+m)*(i+o)-d*n)
    op=operator()
    assert max(op)<1e-35
    raw={}
    for b in [mp.mpf(3),mp.mpf('3.35')]:
        for z in map(mp.mpf,['.15','.5','.82']):
            u=row(z,b)
            assert abs(fast(z,b)/u-1)<1e-34 and abs(analytic(z,b)/norm(b)/u-1)<1e-34
            dif=[float(direct(float(z),float(b),j)/float(u)-1)for j in [12,24,40]]
            assert abs(dif[-1])<1e-8
            raw[str(b)+'_'+str(z)]=dict(bare=str(u),relative=dif)
    tab={}
    for t in json.loads((root/'results/v15angles.json').read_text())['points']:
        z=mp.mpf(t)
        a=coef(z,32,'.015');d=coef(z,24,'.023',True)
        err=max(abs(g-u)/(1+abs(u))for g,u in zip(a,d))
        assert err<mp.mpf('1e-19') and max(abs(x)for x in a[:2])<mp.mpf('1e-24')
        tab[t]=dict(coeff=[mp.nstr(x,20)for x in a[2:]],scaled=float(err))
        print(t,tab[t],flush=True)
    (root/'results/v15gauss.json').write_text(json.dumps(dict(scope='Born CDR first RRg FFF block 12 only, not physical C',powers=[-2,-1,0],derivative=op,direct=raw,points=tab),indent=1)+'\n')
if __name__=='__main__':run()
