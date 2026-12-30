"""Independent checks for the FAf C moment, its angular measure and the exact residues."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20cmna import *
from v20cmna_exchange import exact,odd,t31
from scipy.special import zeta
from nlo import _g
from v17check_moment import grid
import sympy as s

def exchange():
    t,r=t31()
    y=exact().subs(odd,t)
    ref=read('v20cmna_dalitz')
    assert abs(y-s.sympify(ref['exact']['X']).evalf(48))<48*r
    assert max(abs(float(y)-a)for a in ref['X_numeric'])<2.e-10
    with mp.workdps(38):
        for q in ('.21','.64','.89'):
            u=mp.asin(mp.sqrt(mp.mpf(q)))
            def f(t,k):return _g(mp.sin(t)**2,True)[k]
            d=mp.diff(lambda t:f(t,'g39'),u)
            e=mp.diff(lambda t:f(t,'g25'),u)
            assert abs(d+24*f(u,'g25'))<mp.mpf('1e-33')
            assert abs(e+2*mp.log(mp.tan(u)))<mp.mpf('1e-33')
    return float(y)

def dalitz(n):
    # Ordered sectors with directly evaluated four-dimensional logarithms.
    x,_,w=grid(n)
    h=1/(1+x[:,None]*(1+x[None,:]))
    a=x[:,None]*h
    b=a*x[None,:]
    wt=w[:,None]*w[None,:]*x[:,None]*h**3*6*h*a*b/((h+a)*(h+b)*(a+b))
    v=np.zeros(6)
    p=np.pi**2/6
    for H,A,B in itertools.permutations((h,a,b)):
        f=wt*(A*A+B*B+2*H)/(A*B)
        u=np.log(H);l=np.log(A);m=np.log(B)
        D3=2/3
        D2=2/3*(l+m-u)
        D1=(l*l+m*m-u*u+2*p)/3
        D0=(l**3+m**3-u**3)/9+p*D2-4*zeta(3)/9
        K=(80/27-2*p/3)*(l+m)+11/9-13*p/9-4*zeta(3)/9
        P=(l+m)*13/18-17/54
        v+=[np.sum(f*q)for q in (K,D0,D1,D2,D3,P)]
    return v

def angle_conversion():
    # Direct pointwise check against the older shifted-b projection before
    # integration over z, so no angular quadrature error enters this test.
    from v20na_residue import tree
    c=read('v20cmna_controls')['points']
    tab={str(float(z)):p for z,p in read('v20na_residue').items()}
    dif=[]
    with mp.workdps(38):
        for z in ('.1','.5','.9'):
            q=mp.mpf(z)
            t=tree(q,0)
            def a(n):return 2*mp.diff(lambda b:tree(q,0,b),0,n)
            def h(n):return mp.diff(lambda b:tree(q,b,0),0,n)
            r=str(float(q))
            p=mp.zeta(2)
            y=(h(3)-a(3))/9+(mp.mpf(80)/27-4*p/3)*a(1)+2*p*h(1)/3+(11-13*p)*t/9
            y+=mp.mpf(26)/9*tab[r]['nlo']
            dif.append(float(y)-c[r][2])
    assert max(map(abs,dif))<2.e-8,dif
    return dif

def direct(b,ps,gs):
    return fsum([b['PP'][1][-1],b['PG'][-1],ps['finite'][-1],
                 gs['GS'][1],gs['SS'][1],*(-b['S'][k][1][-1]for k in ('PP','PS','SS'))])

def manual(data):
    x={}
    for z,d in read('v20na_three')['rows'].items():
        a=d['best']
        x[float(z)]=a['G'][1][-1]+a['D'][1][-1]
    table=json.loads(gzip.decompress((out/'v20ninefa_runs.json.gz').read_bytes()))
    for z,y in table['runs'].items():
        h=y['hi']
        x[float(z)]=direct(h['base'],data['alternate'].get(z,h['ps']),h['secondary'])
    for z in new:
        a=data[str(z)]
        b=dict(a['base'][-1])
        if a['pg']:b['PG']=a['pg'][-1]['PG']
        x[z]=direct(b,a['ps'][-1],a['sec'][-1])
    for z,v in data['other'].items():x[float(z)]=direct(*v[-1])
    return x

def check():
    a=read('v20cmna_dalitz')['decimal']
    v=dalitz(90)
    e=v-np.array([a['K'],a['D0'],a['D1'],a['D2'],a['D3'],a['nu1']-4*a['NLO']/3])
    assert max(abs(e))<5.e-8,e
    data=json.loads(gzip.decompress(cache.read_bytes()))
    r=rows(data)
    d=read('v20cmna')
    U={float(z):w for z,w in d['weighted_nodes'].items()}
    assert all(y>0 for y in U.values())
    with mp.workdps(42):
        for k in range(6):
            v=mp.diff(lambda x:4**(-x)*mp.beta(1-x,1-x),0,k)
            w=mp.fsum(u/(6*z*comp(z))*(-mp.log(4*z*comp(z)))**k for z,u in U.items())
            assert abs(w-v)<mp.mpf('1.e-13')*(1+abs(v))
    q=fsum(U[z]*m[1,-1] for z,v in r.items()for m in v[1].values())
    assert abs(q+a['shift']-d['fine']['H5'])<5.e-11
    x=manual(data)
    assert abs(q-fsum(x[z]*w for z,w in U.items()))<5.e-11
    W=terms(enriched())
    assert len(W)==13 and min(W.values())>0
    assert abs(fsum(x[z]*w for z,w in W.items())+a['shift']-d['enriched']['fine']['H5'])<5.e-11
    for y,v in data['other_PS'].items():
        b,_,sec=data['other'][y][1]
        x[float(y)]=direct(b,v,sec)
    assert abs(fsum(x[z]*w for z,w in W.items())+a['shift']-d['enriched']['alternate_PS']['H5'])<5.e-11
    assert abs(fsum(w*16*z*(1-z)/6 for z,w in W.items())-8/15)<2.e-14
    assert abs(s.sympify(read('v20cmna_dalitz')['exact']['H3_with_shift']).evalf(24)-d['H3']-a['shift'])<1.e-11
    assert abs(a['shift']-(a['K']-a['D0']+26*a['NLO']/9))<5.e-12
    p=read('v20cmna_controls')
    assert max(map(abs,p['rules'][0]['deviation']))<.03
    print('X',exchange(),'K,D0,D1,D2,D3,P0+T0 direct Dalitz gaps',e,'H5',q+a['shift'])
    print('pointwise shift gaps',angle_conversion())
    if 'H4'in d:
        assert abs(d['H3']+d['H4']+q+a['shift']-d['total'])<1.e-10
        print('total',d['total'])

if __name__=='__main__':check()
