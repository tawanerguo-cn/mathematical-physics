"""Symbolic projections, polynomial null space, and cross-checks."""
from pathlib import Path
import sys, json, csv
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import sympy as s
import moments as m
import moments_exact as me
from moments import CF,CA,F,ep,Q
Z,T,U=map(s.zeta,(2,3,4))
phys={CF:Q(4,3),CA:3,F:Q(5,2)}
results=ROOT/'results'

def test_low():
    for n in (1,2):
        for u,v in zip(m.contacts(n),(ep.v0(n),ep.v1(n))):assert s.expand(u-v)==0
        assert s.expand(m.regmoment(n,1)-ep.m2(n))==0
        assert s.expand(m.closed(n,0)-ep.total(n))==0
        assert s.expand(m.closed(n,1)-ep.total(n)/2)==0
    A=CF*(24*Z-33)
    B=CF**2*(-Q(8947,224)-201*T/7+12*U+101*Z/4) + CF*CA*(-Q(209821,840)-48*U+247*Z/3+7057*T/35)+ CF*F*(-2728*T/35-42*Z+Q(18759,140))
    for n,r in enumerate([A,B],1):assert s.expand(m.cparam(n)-r)==0
    for f in (m.open_fp,m.closed):
        try:f(3,0)
        except NotImplementedError:pass
        else:raise AssertionError('must not silently return the full a^3 result')

def bootstrap():
    z=s.symbols('z')
    def M(p,j):
        return sum(c/(k[0]+j+1) for k,c in s.Poly(p,z).terms())
    def projection(f):
        return s.Matrix([M(f,0),M(f,1),6*(M(f,1)-M(f,2))])
    b=[z*(1-z)*z**j for j in range(9)]
    C=s.Matrix.hstack(*map(projection,b))
    N=s.Matrix.hstack(*C.nullspace())
    assert C.rank()==3 and N.shape==(9,6) and C*N==s.zeros(3,6)
    assert C[:2,:].rank()==2
    g=b[0]*(1-5*b[0])
    x=2*z-1
    f=b[0]*x*(7*x**2-3)
    assert projection(g)[:2]==[0,0] and projection(g)[2]!=0
    assert projection(f)==s.zeros(3,1) and M(f,3)!=0
    E=C.col_join(s.Matrix([[6*(M(t,j+1)-M(t,j+2)) for t in b] for j in [1,2]]))
    N5=s.Matrix.hstack(*E.nullspace())
    P=b[0]*x*(33*x**4-30*x**2+5)
    assert E.rank()==5 and N5.cols==4 and E*N5==s.zeros(5,4)
    assert [M(P,j) for j in range(5)]==[0]*5 and M(P,5)!=0
    added=dict(new_rows=['6*z^2*(1-z)','6*z^3*(1-z)'],matrix=E.tolist(),rank=E.rank(),null_columns=N5.tolist(),nullity=N5.cols,
               counterexample=P,unused_z5=M(P,5))
    return dict(all_three_weighted_moments=added,basis=list(map(str,b)),constraints=['1','z','6*z*(1-z)'],matrix=C.tolist(),
                rank=C.rank(),null_columns=N.tolist(),nullity=N.cols,
                input_counterexample=dict(expr=g,projections=list(projection(g))),
                stronger_counterexample=dict(expr=f,projections=list(projection(f)),unused_z3=M(f,3)))

def test_bootstrap():
    bootstrap()

def check_ff():
    c=me.coeffs()['total']
    assert s.expand(c[0]*CF-m.cparam(1))==0
    assert s.expand(c[1]*CF-m.cparam(2).coeff(F))==0
    ref=-Q(71092151,132300)+296*s.pi**4/175+1390*s.pi**2/81+3115124*T/11025
    assert s.expand(c[2]-ref)==0
    tab=json.loads((results/'moments_v0.json').read_text())['leading_nf']
    for i,row in enumerate(tab):
        v=s.sympify(row['delta'])
        if i<2:assert s.expand(v-ep.v0(i+1).expand().coeff(F,i).coeff(CF))==0
        else:assert s.expand(v+742*T/45-2257*s.pi**2/16200-Q(7738451,1215000))==0
        assert row['lp_error']=='0'
    E=list(csv.DictReader((results/'moments_pairs.csv').read_text().splitlines()))
    maxerr=max(abs(float(t[k])) for t in E for k in ('rel_obs','rel_G','rel_G_tensor'))
    assert len(E)==36 and maxerr<1.e-14
    data=[]
    for r in csv.DictReader((results/'moments_quadrature.csv').read_text().splitlines()):
        ds=[abs((s.Rational(r[key])-u).evalf(8)) for key,u in zip(('A_over_CF','Bf','Cff'),c)]
        data.append(dict(n=int(r['n']),abs_error=ds))
    assert max(data[-1]['abs_error'])<1.e-11
    return dict(quadrature=data,angular_max_rel=maxerr,SU3_nf5_Cff=(Q(25,3)*c[2]).evalf(25))
def compare_higher():
    grids=json.loads((results/'moments_higher_num.json').read_text())
    errs={}
    sec=json.loads((results/"moments_secondary.json").read_text())
    for j,filename in enumerate(('exact','higher1','higher2')):
        c=json.loads((results/f'moments_{filename}.json').read_text())['total']
        f=[s.sympify(t['exact']) for t in c]
        for k in [1,2]:
            y=6*(m.open_fp(k,j+1)-m.open_fp(k,j+2))
            assert s.expand(y).coeff(CF).coeff(F,k-1)==f[k-1]
        d=[[abs((i-s.Rational(t)).evalf(10)) for i,t in zip(f,grid['values'][str(j)])] for grid in grids]
        assert max(d[-1])<s.Rational(1,10**15)
        err={'total':d}
        parts=dict(sec[j],PP=json.loads((results/f'moments_{filename}.json').read_text())['PP'])
        for name,terms in parts.items():
            quant=[s.sympify(t['exact']) for t in terms]
            diff=[[abs((i-s.Rational(q)).evalf(10)) for i,q in zip(quant,g['parts'][name][str(j)])] for g in grids]
            assert max(diff[-1])<s.Rational(1,10**15)
            err[name]=diff
        errs[j]=err
    return errs

def test_higher():
    compare_higher()

def test_ggg():
    from moments_ggg import outer,v
    data=json.loads((results/'moments_ggg.json').read_text())
    from moments_ggg_weight import numerical
    weight=json.loads((results/'moments_ggg_z1mz.json').read_text())
    q=s.sympify(weight['exact'])
    assert len(q.free_symbols)==163
    assert abs(numerical(q,dps=34)-s.Rational(weight['decimal']))<s.Rational(1,10**23)
    assert abs(s.Rational(weight['exact_minus_dalitz50']))<s.Rational(1,10**27)
    for key,row in data.items():
        b=json.loads((ROOT/f'data/moments_ggg_{key}.json').read_text())
        z=outer({tuple(w):s.sympify(c,locals={'v':v}) for w,c in b})
        assert s.expand(z-s.sympify(row['exact']))==0
        assert abs(s.Rational(row['exact_minus_dalitz50']))<s.Rational(1,10**16)

def test_matching():
    import moments_matching
    d=moments_matching.matching()
    bare=json.loads((results/'moments_hard.json').read_text())
    assert list(map(int,bare['pole_and_finite_residual']))==[0,0,0]
    H=list(map(s.sympify,bare['H_sum']))
    dmz={k:ep._read(v) for k,v in json.loads((ROOT/'data/endpoints_dmz.json').read_text()).items()}
    V=list(s.sympify(r['delta']) for r in json.loads((results/'moments_v0.json').read_text())['leading_nf'])
    X=[0,-Q(28,25)*d['Hg1_log_moments_over_CF'][0]+Q(4,5)*d['Hg1_log_moments_over_CF'][1],d['lower_order_products']]
    jet=[]
    for j in range(3):
        jet.append(s.expand(2*(2**(j+1)*V[j]-H[j]-X[j])))
    for j in (0,1):assert s.expand(jet[j]-dmz[f'J_q_{j+1}'].coeff(CF).coeff(F,j))==0
    assert s.expand(jet[2]-s.sympify(bare['Jq3_ff']))==0
    assert s.expand(jet[2]+Q(2203815863,7290000)-19738*s.pi**2/2025+3832*s.zeta(3)/27)==0

def test_sia():
    from moments_sia import project,alt
    from moments_ggg_weight import numerical
    sing=json.loads((results/'moments_singlet_reduced.json').read_text())
    want=s.sympify(sing['V0_over_kappa'])
    form=alt(project(2,(3,0,0,0,1)))/8
    assert s.expand(form-s.sympify(json.loads((results/'moments_singlet.json').read_text())['V0_over_kappa']))==0
    assert abs(numerical(form-want,34))<s.Rational(1,10**24)
    assert s.expand(alt(project(2,(3,1,0,2,0)))-s.sympify(json.loads((results/'moments_hard.json').read_text())['Hq3_ff']))==0
    for entry in json.loads((results/'moments_sia.json').read_text()).values():
        assert abs(s.Rational(entry['1']['residual']))<s.Rational(1,10**29)

def test_contact_table():
    data=json.loads((results/'moments_contacts.json').read_text())
    bulk=json.loads((results/'moments_sia_reduced.json').read_text())
    assert len(bulk)==11 and all(v['residual']=='0' for v in bulk.values())
    assert len(data)==7 and sum(row['unknown_Jq3_in_h'] for row in data.values())==5
    for key,row in data.items():
        val,base=s.sympify(row['V0']),s.sympify(row['known_base'])
        if key in ('ff','S'):
            assert not val.free_symbols
        else:
            assert s.expand(val-base-s.Symbol('J_'+key)/16)==0
        assert s.expand(base-s.sympify(row['mixed_in_a'])-s.sympify(bulk[key]['exact'])/8)==0
    assert s.expand(s.sympify(data['S']['V0'])-s.sympify(json.loads((results/'moments_singlet_reduced.json').read_text())['V0_over_kappa']))==0

def test_ff():
    check_ff()

if __name__=='__main__':
    test_low()
    test_ggg()
    test_matching()
    test_sia()
    test_contact_table()
    report=dict(higher_abs=compare_higher(),leading_nf=check_ff(),polynomial_ambiguity=bootstrap())
    for n in (1,2):
        cm=m.cparam(n)
        report['order%d'%n]=dict(V0=m.contacts(n)[0],V1=m.contacts(n)[1],cparam=cm,cparam_SU3_nf5=cm.subs(phys).evalf(24),
                    closed_monomials=[m.closed(n,p) for p in range(7)],
                    regular_monomials=[m.regmoment(n,p) for p in range(7)])
    (results/'moments_checks.json').write_text(json.dumps(report,default=str,indent=2)+'\n')
    print(report['leading_nf'])
    print(report['polynomial_ambiguity']['stronger_counterexample'])
    print("moments passed")
