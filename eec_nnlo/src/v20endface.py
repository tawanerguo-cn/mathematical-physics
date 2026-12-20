"""Forward shifted Mellin poles of the complete open EEC, Born and a^3.

b=-epsilon, mu=Q. A_n=Res_{alpha=-n b} M(alpha,b). Both evaluators take
the *b^1* coefficient of A_2 and A_3. No unregulated alpha=0 integral.
"""
from functools import lru_cache
from pathlib import Path
import json
import sympy as s
from endpoints import CF,CA,F,S,_read,small
from v20end import BASIS,proj
from v20end_barnes import evaluate
from v20end_match import e,K1,gamma,xshift,D,b0,b1,u,j,cut,ec,I,exact_zero

ROOT=Path(__file__).resolve().parents[1]
FILE=ROOT/'results/v20endface.json'
H0=j/2

def read(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8'))

@lru_cache(None)
def known(key,*,without_vv=False):
    """Contact = known + A2b/2 + A3b/3. without_vv uses only RR+RV+UV4 faces."""
    if key=='ff':key='Fff'
    return _read(read('results/v20endface.json')['colors'][key]['offset_noVV' if without_vv else 'offset'])

def v0(key,A2b,A3b,*,without_vv=False):
    """Use all cuts unless without_vv=True. Inputs are coefficients of b, not epsilon."""
    return s.expand(known(key,without_vv=without_vv)+s.sympify(A2b)/2+s.sympify(A3b)/3)

def residues(key,*,without_vv=False):
    """Known Laurent coefficients of A2, A3 with unresolved b^1 pieces symbolic."""
    if key=='ff':key='Fff'
    row=read('results/v20endface.json')['colors'][key]
    ext='_noVV' if without_vv else ''
    return {n:{int(k):_read(v) for k,v in row['A'+str(n)+ext].items()} for n in (2,3)}

def vv1(hi):
    # One-loop interference in a C_F units.
    t=-(2-e+2*e**2)*(1-s.pi**2*e**2/2+s.pi**4*e**4/24)/(e**2*(1-2*e))
    return evaluate([(t,[1+e,1-e,1-e],[1-2*e])],hi)

@lru_cache(None)
def d1(n):
    """Mellin moment N=3-2n*epsilon of bare SIA at h, vector [q,g]."""
    parts=[[],[]]
    w=2-2*n*e
    for c,p,q,r in [(1-e,1,-1,0),(1-e,-1,1,0),(2,-1,-1,1),(-2*e,0,0,0)]:
        X,Y,Z=[t+1-e for t in (p,q,r)]
        parts[0].append((c,[X,Y,Z,Y+Z+w],[1-e,Y+Z,X+Y+Z+w]))
        parts[1].append((s.sympify(c)/2,[X,Y,Z,X+Y+w],[1-e,X+Y,X+Y+Z+w]))
    val=CF*s.Matrix([evaluate(parts[0],2)+vv1(2),evaluate(parts[1],2)])
    return cut(val,-2,2)

@lru_cache(None)
def h1(n):
    return cut(d1(n)-xshift(n)*H0/e,-2,2)

def h2prime():
    """Independent x^2 log(x) projection of the two-loop SIA tables."""
    from moments_contacts import tab,log_kernel
    from moments_euler import generate
    known={(-1,):s.log(2)}
    for i in range(2,6):generate(i,known)
    replace={s.Symbol('G'+''.join('M' if a==-1 else str(a) for a in w)):v
             for w,v in known.items()}
    out=[0,0]
    for label,arr in tab.items():
        for t,w,c in arr:
            n,f,a,r,sg,i,jj,k,*z=t
            if n!=2:continue
            assert not sg
            coeff=s.Rational(c)*dict(g=s.Rational(1,4),v=s.Rational(1,2),p=F)[label[1]]
            coeff*=CF**f*CA**a*F**r*s.prod(s.zeta(l)**q for l,q in enumerate(z,2))
            out[int(label[1]=='g')]+=coeff*log_kernel(i,jj,k,tuple(w),1)
    v=s.Matrix([s.expand(f.xreplace(replace)) for f in out])
    assert v.free_symbols<={CA,CF,F}
    return v

@lru_cache(None)
def tree_e2():
    """All [epsilon^2]K2 three-body cuts, CDR, h scheme. No numerical moments."""
    tbl=read('results/v20k2.json')
    cs={'q':{'FF':CF**2,'FA':CF*CA,'Ff':CF*F},'g':{'AA':CA**2,'Af':CA*F,'Ff':CF*F}}
    ref=read('results/v20end_match.json')['K2_three_required']
    for name,colors in cs.items():
        for p,expr in ref[name].items():
            assert s.expand(sum(m*_read(tbl[name][k].get(p,'0')) for k,m in colors.items())-_read(expr))==0
    for name,file,path in [('g','v20endface_gluon',['K2g_CF_F_three']),('q','v20end_barnes',['2','K'])]:
        ref=read('results/'+file+'.json')
        for p in path:ref=ref[p]
        assert s.expand(_read(ref).coeff(e,2)-_read(tbl[name]['Ff']['2']))==0
    return s.Matrix([[sum(m*_read(tbl[name][k]['2']) for k,m in cs[name].items()) for name in 'qg']])

def exported_bare():
    """K2 and K3 known parts plus explicit unresolved three- and four-particle moments."""
    a=read('results/v20end_match.json')
    calc=read('results/v20end_barnes.json')
    pair=read('results/v20end_pair.json')['coefficients']
    def val(x):return sum(e**int(i)*_read(t) for i,t in x.items())
    k2=s.Matrix([[val(a['K2_total_required'][r]) for r in 'qg']])
    k2+=e**2*s.Matrix([[val(pair['one_tree']).coeff(e,2),
                       (val(pair['gluon_gg'])+val(pair['gluon_qq'])).coeff(e,2)]])
    k2+=e**2*tree_e2()
    k3=val(a['K3_total_required']['q'])
    k3+=e*(val(pair['nnlo_pair']).coeff(e,1)+CF*F**2*_read(calc['3']['K']).coeff(e,1)
            +CF**2*F*_read(read('results/v20endface_ss.json')['secondary_complete']).coeff(e,1)
            +sum(m*s.Symbol('R_'+k) for k,m in list(BASIS.items())[:5]))
    return k2,k3

def vv_faces():
    """Two nontrivial VV residues through b^1 with three-body UV included.

    The q->qg interference must be known one further epsilon order because
    the two-body hard virtual form factor has an epsilon^-2 double pole.
    """
    from v20end_pair import amplitudes,tensor,integral
    tw=read('results/v20end_pair.json')['coefficients']
    tree,one,_=amplitudes()
    q=integral(tensor(one,tree,3,2),2,3)
    a2=s.expand(q*(CF*vv1(2)-b0/e)/8)
    a3=sum(e**int(p)*_read(x)/16 for p,x in tw['nnlo_pair'].items())
    return a2,a3,q

def calc():
    h2=s.Matrix([D['heeq2'],D['heeg2']])
    h2d=h2prime()
    mes=read('results/moments_sia_reduced.json')
    h3=sum(m*_read(mes['ff' if k=='Fff' else k]['exact']) for k,m in BASIS.items())
    for n in (0,1,2):
        exact_zero(ec(h1(n),-1))
        exact_zero(ec(h1(n),-2))
        exact_zero(ec(h1(n),0)-s.Matrix([D['heeq1'],D['heeg1']]))
    exact_zero(ec(h1(1)-h1(0),1)+2*s.Matrix([D['dheeq1'],D['dheeg1']]))
    # Introduce the unknown O(e) coefficient of H2 explicitly and cancel analytically.
    dq,dg=s.symbols('dH2q dH2g')
    h2e=s.Matrix([dq,dg])
    G=gamma(0)
    Z1=G/e
    Z2=(gamma(1)+Z1*(G-b0*I))/(2*e)
    Z3q=(gamma(2,0,'q')+Z1*(gamma(1)-b1*I)*j+Z2*(G-2*b0*I)*j)/(3*e)
    self3=(h3+(u*(Z1*(h2+e*h2e)+Z2*h1(0)+Z3q/2))[0])/8
    g=xshift(1)
    gp=gamma(1,0,'q')-2*e*gamma(1,1,'q')+2*e**2*gamma(1,2,'q')
    R13=gp/(2*e)+g*(g-3*b0*I)*j/(2*e**2)+(b0**2/e**2-b1/(2*e))*j
    vec=h2+e*(h2e-2*h2d)+(g-b0*I)*h1(1)/e+R13/2
    A1=s.expand((K1()*cut(vec,-2,1))[0]/8)
    self3=s.expand(self3)
    offset=s.expand(self3.coeff(e,0)-A1.coeff(e,1))
    assert offset.free_symbols<={CF,CA,F,S}
    k2,k3=exported_bare()
    A2=s.expand((k2*(d1(2)-2*b0*H0/e))[0]/8)
    A3=s.expand(k3/16)
    VV2,VV3,kvv=vv_faces()
    reduced=s.expand(offset-VV2.coeff(e,1)/2-VV3.coeff(e,1)/3)
    # Physical a^3 small-angle logarithm tower and cancellation of all poles at fixed z.
    A=[A1,A2,A3]
    for l in range(3):
        poly=sum((-i)**l*t/s.factorial(l) for i,t in enumerate(A,1))
        assert s.expand(poly.coeff(e,-l)-small(3)[l])==0
        for k in range(-2,-l):assert s.expand(poly.coeff(e,k))==0
    # Endpoint alpha=0 at fixed b: cancellation of poles through the inclusive rate.
    for k in range(-3,0):
        assert s.expand(self3.coeff(e,k)-sum(t.coeff(e,k+1)/i for i,t in enumerate(A,1)))==0
    return {'A1':A1,'A2':A2,'A3':A3,'A2_VV':VV2,'A3_VV':VV3,
            'A2_noVV':s.expand(A2-VV2),'A3_noVV':s.expand(A3-VV3),'self':self3,
            'offset':offset,'offset_noVV':reduced,'H2prime':h2d,
            'H1':h1(0),'D1_shift2':d1(2),'K2q_pair_e3':kvv.coeff(e,3)}

def serialize(out):
    result={'scheme':'Born, a^3 at mu=Q, b=-epsilon. A_n is the residue in alpha at -n b.',
            'formula':'V0=offset + [b]A2/2 + [b]A3/3. offset_noVV goes with A2_noVV,A3_noVV.',
            'noVV':'Use bare RR+RV plus four-body UV. All renormalized three-body VV contributions to these two residues have been removed.',
            'symbols':'All K2 terms are exact. R is the unevaluated [epsilon] K3 three- and four-particle sum after subtracting FFf secondary PS and SS real+virtual.',
            'colors':{}}
    for key in BASIS:
        row={k:str(proj(out[k],key)) for k in ('offset','offset_noVV')}
        for label in ('A1','A2','A3','A2_VV','A3_VV','A2_noVV','A3_noVV','self'):
            top={'A1':0,'self':-1}.get(label,1)
            lo=-4 if ('VV' in label) else (-3 if label=='self' else -2)
            row[label]={str(k):str(proj((-1)**abs(k)*out[label].coeff(e,k),key))
                        for k in range(lo,top+1)}
        result['colors'][key]=row
    result['extra_h_convention_epsilon']={k:[str(t) for t in out[k]]
                 for k in ('H1','D1_shift2','H2prime')}
    result['extra_h_convention_epsilon']['K2q_pair_e3']=str(out['K2q_pair_e3'])
    return result

if __name__=='__main__':
    y=calc()
    jdata=serialize(y)
    FILE.write_text(json.dumps(jdata,indent=2)+'\n',encoding='utf-8')
    for key in BASIS:
        print(key,known(key),flush=True)
