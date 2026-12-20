from v15gauss_run import *
from v15kernel import jets,evaluate,polys,Q,rrblocks,val,C
from v15g_moment import moment
from v15angles import dalitz
from v15forest import F,C as CA,f,colors
def check():
    mp.dps=33
    ang=json.loads((root/'results/v15angles.json').read_text())['points']
    assert max(v for d in ang.values() for v in d['errors'].values())<5e-13
    v=ang['0.5']
    a=dalitz('0.5',15)
    ref=np.r_[np.array(v['RR_double']).ravel(),np.array(v['RR_minus_I4']).ravel(),v['shift_from_min']]
    assert max(abs(a-ref)/(1+abs(ref)))<1e-14
    old=json.loads((root/'results/v12pair.json').read_text())
    new=json.loads((root/'results/v15forest.json').read_text())['blocks']
    for k,L in [('connected','connected_R'),('RR_minus_I4','RR_minus_I4')]:
        for j,u in enumerate(old[L]):
            assert S.expand(sum(c*S.sympify(t[j])for t,c in zip(new[k],colors))-S.sympify(u))==0
    assert max(operator())<1e-26
    zz=mp.mpf('.5');hh=mp.mpf(3)
    assert abs(direct(.5,3,24)/float(fast(zz,hh))-1)<1e-7
    assert abs(row(zz,hh)/fast(zz,hh)-1)<1e-25
    tab=json.loads((root/'results/v15gauss.json').read_text())['points']
    assert max(abs(x-mp.mpf(y)) for x,y in zip(coef(zz,18,'.02')[-3:],tab['0.5']['coeff']))<1e-15
    assert abs(moment(mp.mpf('1.1'),130,15)/moment(mp.mpf('1.1'),180,17)-1)<1e-16
    # independent mixed high derivatives of the scalar hypergeometric function
    _,w,E,N=next(rrblocks('RRg'));u={k:Q(i+1,3)for i,k in enumerate(sorted(set(E)))}
    r=[Q(2,9),Q(3,9),Q(4,9)]
    h=mp.mpf('1.27');z=mp.mpf('.71')
    for pair in [(0,1),(0,2)]:
        d=jets(pair,r,u,N)
        p=[[(t,val(q))for t,q in a.terms()]for a in polys(pair,r,u)]
        def scalar(*x):
            D,T,V=[mp.fsum(q*mp.fprod(xi**int(k) for xi,k in zip(x,t) if k) for t,q in a if all(y or not j for y,j in zip(x,t)))for a in p]
            n=2*h+1
            return D**(h+1)*T**(-n)*mp.hyp2f1(n,n,6*h,z*(1-V/T))
        n=2*h+1
        star=(mp.gamma(2*h)/mp.gamma(h))**3*mp.gamma(n)**2/(2*mp.gamma(h)*mp.gamma(6*h))*(z*(1-z))**(h-1)
        ref=star*sum(val(c)*mp.diff(scalar,(mp.zero,)*10,tuple(map(int,e))) for e,c in N.terms())
        err=abs(ref/evaluate(d,z,h)-1)
        print(pair,err)
        assert err<1e-25
    print('Integrated poles, angular projection, coupled source derivatives, tensor row and moment passed')
if __name__=='__main__':check()
if __name__=='__main__':
    from v15star import FD,star,total
    from v15pivot import build,integral
    r=[Q(2,9),Q(1,3),Q(4,9)]
    _,_,E,N=next(rrblocks('RRg'))
    u={m:Q(i+1,3) for i,m in enumerate(sorted(set(E)))}
    h=mp.mpf('3.35')
    b=build((0,2),r,u,N,18)
    assert abs(integral(b,2,mp.mpf('.42'),h)-mp.mpf('342.85453779234036508040231848942'))<1e-22
    x=[mp.mpf('-2.5'),mp.mpf('.3')];p=[mp.mpf('1.2'),mp.mpf('2.8')]
    assert abs(FD(3,8,p,x)-mp.quad(lambda t:t**2*(1-t)**4*mp.fprod((1-a*t)**(-b)for a,b in zip(x,p)),[0,1])/mp.beta(3,5))<1e-25
    _,_,E,N=next(v for v in rrblocks('RRg') if v[2]==(5,9,13,13,18,18))
    u={m:Q(i+1,3) for i,m in enumerate(sorted(set(E)))}
    d=star((0,2),r,u,N,[5,9])
    assert abs(total(d,[1,1],mp.mpf('.53'),h)/mp.mpf('0.000005454259591612215557622258761377')-1)<1e-23
    print('Rank-one Schwinger parameter, two-edge interference and negative Lauricella argument passed')
