from v16local import *
from v15kernel import jets,Q
from v16series import series,ibp
from v16geom import factors
def compare(N,e,d,R):
    n=len(R);z=mp.mpf('.47');b=mp.mpf('.18');h=1+b;eta=2*h+1
    V=np.array(d['rays'])[R]
    x=[Q(k+2,n+3) for k in range(n)]
    S=prepare(d,R,N,z)
    got=S(list(map(val,x)),False)(b)
    a,c,y,*v=[prod(t**int(k) for t,k in zip(x,L)) for L in V.T]
    r=[m/(a+c+1) for m in (a,c,Q(1))]; u={m:t*(a+c+1) for m,t in zip(sorted(set(e)),v)}
    (D,T,G),J=jets((0,1),r,u,N)
    D=val(D);rho=val(y/(1+y));t=rho*z;K=(1-t)*val(T)+t*val(G)
    f=mp.fsum(val(w)*mp.binomial(h+1,i)*D**(h+1-i)*(-1)**(j+k)*mp.rf(eta,j+k)*K**(-eta-j-k)*(1-t)**j*t**k/(factorial(j)*factorial(k))for (i,j,k),w in J.items())
    f*=mp.exp(-3*mp.euler*b)*mp.gamma(eta)/(2*h*mp.gamma(h)*mp.gamma(4*h-1))*(z*(1-z))**b
    f*=rho**eta*(1-rho)**(4*h-1)*val(prod(r))**h*abs(int(fmpz_mat(V.tolist()).det()))/val(prod(x))
    f*=mp.fprod(val(t)**e.count(k)/factorial(e.count(k)-1)for k,t in u.items())
    print('Direct source vs torus',e,abs(got/f-1))
    assert abs(got/f-1)<1e-24
    return S(list(map(val,x)))(b)
def test():
    mp.dps=37
    A=json.load(open(root/'results/v16atlas.json'))
    assert len(A)==265 and sum(d['cones']for d in A)==511762
    P=json.load(open(root/'results/v16all.json'))
    assert len(P)==630
    for d in P+A:
        assert min(d['lower'])>=-1 and all(s>=0 and (s or l>0)for l,s in zip(d['lower'],d['slope']))
    X=json.load(open(root/'results/v16fifth.json'))
    assert sum(len(L)for e,L in X)==55 and sum(x['nonzero'] for e,L in X for x in L)==206
    assert not any(any(x['colors'].values())for e,L in X for x in L)
    sample=json.load(open(root/'results/v16local.json'))['samples'][0]
    d={tuple(v['masks']):v for v in A};p=q=False
    for c,k,e,N in parents():
        if k:continue
        if not p and c==sample['color'] and list(e)==sample['masks']:
            R=sample['indices'];compare(N,e,d[e],R)
            x=[mp.mpf(i+3)/(len(R)+6)for i in range(len(R))]
            a=contour(prepare(d[e],R,N,mp.mpf('.5'))(x))
            assert max(abs(t-mp.mpf(v))for t,v in zip(a,sample['local_b']))<1e-19
            p=True
        if not q and min(d[e]['lower'])<0 and len(N)<15:
            V=np.array(d[e]['rays'])
            rr=subdiv(V,factors(e,False))
            R=next(r for r in rr if min(np.array(d[e]['lower'])[r])<0)
            g=compare(N,e,d[e],R.tolist())
            assert mp.isfinite(g);q=True
        if p and q:break
    assert p and q
    data=json.load(open(root/'results/v16linked.json'))['points']
    for z in ('.1','.5','.9'):
        a=series(z,460)
        assert max(abs(x-mp.mpf(y))for x,y in zip(a,data[str(float(z))]['analytic_b']))<1e-18
        assert max(abs(ibp(float(z),16)-np.array(a,float))/(1+abs(np.array(a,float))))<.0005
    print('v16 source, fan, overlap, Laurent and linked IBP tests passed')
if __name__=='__main__':test()
if __name__=='__main__':
    from v16moment import sumrule,independent
    a=sumrule(14000)
    assert abs(a[0]-np.pi**2/4+19/8)<1e-11
    assert max(abs(a-independent(120)))<3e-7
    print('coupled full-angle C moment passed')
