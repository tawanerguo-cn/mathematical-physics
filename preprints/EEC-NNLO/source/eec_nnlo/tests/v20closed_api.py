"""Independent symbolic scale and normalization tests using the v19 archives."""
from functools import lru_cache
from pathlib import Path
import sys,json
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import v20closed as api

CF,CA,F,S,L=s.symbols('CF CA F S L')
basis={'FFF':CF**3,'FFA':CF**2*CA,'FAA':CF*CA**2,'FFf':CF**2*F,
       'FAf':CF*CA*F,'Fff':CF*F**2,'S':S}
keys=(*basis,'nf5')
weights=tuple(('small',j)for j in range(3))+tuple(('back',j)for j in range(6))
fields=weights+('v0','v1','total','mu0','mu1')
labels={str(k):k for k in (CF,CA,F,S,L)}
charges=(2,-1,-1,2,-1)
Nc=s.Integer(3)
em=s.Rational(sum(charges)**2,sum(x*x for x in charges))
su={CF:(Nc**2-1)/(2*Nc),CA:Nc,F:s.Rational(len(charges),2),
    S:em*(Nc**2-1)*(Nc**2-4)/Nc**2}
def load(name):
    return json.loads((ROOT/'results'/name).read_text(encoding='utf8'))
def exact(x):return s.sympify(x,locals=labels)
def equal(x,y,where):
    v=s.expand(x-y)
    if v:raise AssertionError((where,v))
def item(row,k):
    if isinstance(k,tuple):
        name,i=k
        return exact(row[name][i])if i<len(row[name])else s.S.Zero
    return exact(row[k])
def flat(row):
    assert set(row)=={'small','back','v0','v1','total','mu0','mu1'}
    assert len(row['small'])==3 and len(row['back'])==6
    return {k:item(row,k) for k in fields}

def inputs():
    d=load('endpoints.json')['exact']
    hard=load('moments_contacts.json')
    data=[]
    for n in range(4):
        row=d[str(n)]
        t={k:item(row,k) for k in weights+('v1','total')}
        t['mu1']=exact(row['m2'])
        if n<3:t['v0']=exact(row['v0'])
        else:
            assert row['v0']is None
            v=0
            for c,col in basis.items():
                a=hard['ff'if c=='Fff'else c]
                assert exact(a['color'])==col
                j=api.coefficient(c,'J3q')
                hard_term=exact(a['H3_in_h'])/8+exact(a['mixed_in_a'])
                equal(hard_term,exact(a['known_base']),('SIA and mixing',c))
                dc=exact(a['V0'])
                if a['unknown_Jq3_in_h']:
                    assert dc.free_symbols=={s.Symbol('J_'+c)}
                    dc=dc.subs(s.Symbol('J_'+c),j)
                else:assert c in ('Fff','S')and not dc.free_symbols
                equal(dc,hard_term+j/16,('v19 contact',c))
                equal(dc,api.coefficient(c,'v0'),('v20 contact',c))
                v+=col*dc
            t['v0']=s.expand(v)
        t['mu0']=s.expand(t['total']-t['v0']-t['v1'])
        data.append(t)
    return data

def scale(data):
    # Solve d B_n/dL = sum_r (n-r-1) beta_r B_(n-r-1) / 2^(r+1).
    betas=((11*CA-4*F)/6,(34*CA**2-20*CA*F-12*CF*F)/12)
    Born=[]
    for n in range(4):
        row={}
        for k in fields:
            rhs=sum((n-j-1)*q*Born[n-j-1][k]for j,q in enumerate(betas)if j+1<n)
            row[k]=s.expand(data[n][k]+s.Poly(rhs,L).integrate().as_expr())
        Born.append(row)
    total=[]
    for n in range(4):
        row={k:s.expand(Born[n][k]-sum(Born[i]['total']*total[n-i][k] for i in range(1,n+1)))
             for k in fields}
        if n:assert not row['total']
        total.append(row)
    return Born[-1],total[-1]

def project(row):
    out={c:{}for c in keys}
    for k,a in row.items():
        p=s.Poly(a,CF,CA,F,S)
        for c,m in basis.items():out[c][k]=p.coeff_monomial(m)
        equal(a,sum(m*out[c][k]for c,m in basis.items()),('color span',k))
        out['nf5'][k]=s.expand(a.subs(su))
    return out

@lru_cache(None)
def kernel(n):
    # t*B(n+1,t) = prod_i (1+t/i)^(-1), the generating function
    # for all logarithmic plus moments at z=1.
    if not n:return (s.S.Zero,)*9
    expansion=[s.S.One]+[s.S.Zero]*6
    for j in range(1,n+1):
        for k in range(1,7):expansion[k]-=expansion[k-1]/j
    return tuple((-1)**k*s.factorial(k)/s.Integer(n)**(k+1)for k in range(3))+tuple(
        s.factorial(k)*expansion[k+1] for k in range(6))

def polynomial(c,t,norm):
    # Synthetic R2 and R6 inputs. R3 through R5 must remain symbolic.
    phi=s.symbols('w0:7')
    supplied={2:s.Symbol('R2'),6:s.Rational(31,37)}
    expr=api.polynomial(c,phi,supplied,scale_log=L,normalized_total=norm)
    tagged=s.Poly(expr,*phi)
    assert tagged.total_degree()<=1 and not tagged.coeff_monomial(1)
    for n,w in enumerate(phi):
        reg=t['mu'+str(n)]if n<2 else supplied.get(n,s.Symbol('mu'+str(n)+'_'+c))
        expected=reg+t['v1']+(t['v0']if not n else 0)
        expected+=sum(t[k]*q for k,q in zip(weights,kernel(n),strict=True))
        actual=tagged.coeff_monomial(w)
        equal(actual,expected,('polynomial',c,n,norm))
        if n<2:equal(actual,t['total']/(n+1),('sum rule',c,n,norm))

def v19_checks(c,table,norm):
    if c!='Fff':return
    v=load('nf2_distribution.json')['normalized_total_general'if norm else 'Born_general']
    for k in weights+('v0','v1','total'):
        equal(table[k],item(v,k),('v19 Fff distribution',k,norm))
    if not norm:
        q=load('moments_v0.json')['leading_nf'][-1]
        equal(table['v0'].subs(L,0),exact(q['delta']),'leading-nf Mellin projection')

def direct_numeric():
    result={}
    raw=load('endpoints_contact.json')['grids'][-1]
    v=raw['coefficients']['3']
    for k,name in (('v0','v0'),('v1','v1'),('mu0','m_reg'),('mu1','m_z_reg')):
        error=s.N(api.coefficient('Fff',k)-s.Rational(v[name]),20)
        assert abs(error)<s.Rational(1,10**11)
        result[k]=str(error)
    return {'grid':{k:v for k,v in raw.items()if k!='coefficients'},'exact_minus_grid':result}

def check():
    D=load('v20closed.json')
    assert set(D['colors'])==set(basis)
    assert {exact(k):exact(v)for k,v in D['nf5_substitution'].items()}==su
    assert su[S]==s.Rational(40,99)
    out={'basis':{c:str(m)for c,m in basis.items()},'scheme':'a=alpha_s/(2*pi), L=log(mu^2/Q^2)',
        'v19_reference':['endpoints.json','moments_contacts.json','moments_v0.json',
                         'nf2_distribution.json','endpoints_contact.json'],
        'v19_limit':'Five forward contacts require a new J3q. Fff and S have independent v19 forward values.',
        'scale_method':'Symbolic beta recursion on each order, followed by series division at fixed scale.',
        'projection_method':'Beta-function derivatives on z^0 through z^6. R2 and R6 are synthetic test inputs.',
        'substitution':{str(k):str(v)for k,v in su.items()},'tests':{}}
    series=scale(inputs())
    for norm,values in enumerate(series):
        norm=bool(norm)
        expected=project(values)
        label='total_normalized'if norm else 'Born'
        report={}
        for c in keys:
            t=expected[c]
            row=flat(api.endpoints(c,scale_log=L,normalized_total=norm))
            for k,v in row.items():
                assert v.free_symbols<={L}
                equal(v,t[k],('formal scale',norm,c,k))
            polynomial(c,t,norm)
            v19_checks(c,t,norm)
            if not norm:
                raw={k:api.coefficient(c,k)for k in ('small','back','v0','v1','total','mu0','mu1')}
                default=flat(api.endpoints(c))
                for k,v in flat(raw).items():
                    equal(v,t[k].subs(L,0),('archived scale',c,k))
                    equal(v,default[k],('default scale',c,k))
                equal(api.coefficient(c),row['v0'].subs(L,0),('coefficient default',c))
            if c=='nf5':
                for ell in (-s.log(4),s.log(4)):
                    numeric=flat(api.endpoints(c,scale_log=ell,normalized_total=norm))
                    for k,v in numeric.items():equal(v,t[k].subs(L,ell),('mu/Q',c,norm,k,ell))
            report[c]=dict(endpoint_coefficients=len(fields),max_scale_degree=max(int(s.degree(v,L))if v else 0 for v in row.values()),
                           polynomial_degrees=list(range(7)),sum_rules=[0,1],exact_residual=0)
            print(label,c,'passed',flush=True)
        out['tests'][label]=report
        out[label+'_nf5']={str(k):str(v)for k,v in expected['nf5'].items()if k in ('total','v0','v1','mu0','mu1')}
    for name in ('X','J3q','W'):
        combined=sum(w*api.coefficient(c,name)for c,w in basis.items()).subs(su)
        equal(combined,api.coefficient('nf5',name),('nf5',name))
    for name in ('X','J3q','W','v0','v1','total','mu0','mu1','small','back'):
        assert api.coefficient('ff',name)==api.coefficient('Fff',name)
    assert api.endpoints('ff')==api.endpoints('Fff')
    out['nf5_aggregates_checked']=['X','J3q','W']
    out['ff_alias']=True
    out['nf5_explicit_scales']=['Q/2','Q','2Q']
    out['Fff_v19_quadrature']=direct_numeric()
    out['status']='pass'
    path=ROOT/'results'/'v20closed_api.json'
    path.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print('all exact API checks passed',flush=True)
    return out
if __name__=='__main__':check()
