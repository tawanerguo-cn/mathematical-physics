"""Exact auxiliary poles and R4 debit, using only C-weighted Dalitz periods.
The four-body interior is independent of this calculation.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_poles import splitting,F,N,f,v,G,D,z2,z3,sp,save,DEST,json,COLUMNS
from v20hard_c import hard, tree, antenna, records, ly,lz,lw
import time
x,y,l,u,w=sp.symbols('A B H hF hA')
m1,m2,m3,mv=sp.symbols('m1 m2 m3 M2')
BASIS=(x,y,l,u,w)
def local():
    q=sp.Rational(13,2)-6*z2
    g=sp.Rational(67,9)-6*z2
    p=-sp.Rational(23,9)
    J=F*(u+l**2+z2)+N*(w+(x**2+y**2-l**2+z2)/2)
    WG=J+2*(F*q+N*g+f*p)
    WD=J+4*F*q
    W=WG+3*N*z2
    equations=[0]*5
    for A,s,d in [(2*F-N,l,x-y),(N,x,l-y),(N,y,l-x)]:
        for i,V in enumerate((-N,-N*s,W-N*(s**2+m1)/2,
                  W*s-N*(s**3/6+s*m1/2+m2/4),
                  W*(s**2/2+m1)+N*(-s**4/24+mv+(d**2-s**2)*m1/4-s*m2/4-m3/12))):
            equations[i]+=A*V
    spl=splitting()
    for k,H in [('q',(2*F-N)*l+N*x),('q',(2*F-N)*l+N*y),('g',N*(x+y)),('p',N*(x+y))]:
        for i,t in enumerate(spl[k]):
            equations[i+2]+=t.subs({G:WG,D:WD,v:H})
    rows=[]
    for P in equations:
        poly=sp.Poly(P.subs({z2:sp.pi**2/6,z3:sp.zeta(3),sp.Symbol('Z4'):sp.pi**4/90}),F,N,f)
        row=[]
        for t in (F**2,F*N,N**2,F*f,N*f,f**2):
            a={}
            for (i,j,k,r,s),q in sp.Poly(poly.coeff_monomial(t),*BASIS).terms():
                if not q:continue
                assert r+s<=1
                # The antenna and C3 are invariant under y <-> z. Put the
                # higher log power on the outer z integral, so the inner
                # alphabet never needs a pure weight-four 0,-z end word.
                h=tuple(sorted((i,j)))+(k,r,s)
                a[h]=a.get(h,0)+q
            row.append(a)
        rows.append(row)
    return rows

def compute():
    rows=local()
    exps=sorted({h for row in rows for terms in row for h in terms})
    keys={h:'cm'+''.join(map(str,h))for h in exps}
    g=hard._private('amplitude_qqg')
    m=hard._private('amplitude_qqg_moments')
    factors=(tree,*antenna())
    ops={keys[h]:records(factors[h[3]+2*h[4]]*ly**h[0]*lz**h[1]*lw**h[2])for h in exps}
    g.terms_for=m.terms_for=ops.__getitem__
    m.reduction=g.reduction
    start=time.perf_counter()
    exact={}
    for h,k in keys.items():
        assert all(a!=6 for a,i,j,c in g.reduction(k)[2])
        t=m.outer(m.calc('zz',k))
        exact[h]=sp.expand(6*t.subs(sp.Symbol('G21'),sp.pi**2/12))
        print(k,round(time.perf_counter()-start,2),len(str(exact[h])),flush=True)
    assert sp.expand(exact[(0,)*5]-(4*sp.pi**2-33))==0
    vals=dict(zip(exps,m.numerical(sp.Matrix(list(exact.values())),dps=53),strict=True))
    constants=json.loads((DEST/'v20virt_ct.json').read_text(encoding='utf8'))['soft_constants']
    sc=dict(zip((m1,m2,m3,mv),[sp.Float(t,45)for t in constants]))
    def apply(t):
        return str(sp.N(sp.sympify(sum(v*vals[k]for k,v in t.items())).subs(sc),34))
    dec=[[apply(t)for t in row]for row in rows]
    import numpy as np
    from v20virt_c import debit
    delta=np.array(dec[-1],dtype=float)-debit()
    print('exact decimals',dec,'debit double difference',delta,flush=True)
    assert max(abs(delta))<1.e-11
    return dict(scope='C weight, auxiliary a^-4..a^-1 then the soft+collinear debit at a^0 only',
       columns=COLUMNS,powers=list(range(-4,1)),
       basis='cmijkrs integrates log(y)^i log(z)^j log(w)^k hF^r hA^s against C3*T3. Gabc=G(a,b,c;1), m1,m2,m3,M2 as in v20virt.',
       expressions={keys[h]:str(t)for h,t in exact.items()},
       coefficients=[[{keys[k]:str(sp.expand(v)) for k,v in t.items()}for t in row]for row in rows],
       decimal=dec,constant_names=['m1','m2','m3','M2'],constants=constants,debit_binary64_difference=delta.tolist())

if __name__=='__main__':
    save(DEST/'v20cm4_exact.json',compute())

