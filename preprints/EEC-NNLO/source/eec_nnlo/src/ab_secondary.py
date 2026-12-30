"""CF^2 T_F n_f, Abelian two-loop secondary vacuum polarization only.
Includes all detector pairs of this topology. Missing topologies are never set to zero.
"""
from mpmath import mp
import json
from pathlib import Path
from abss_series import value
from longps import components as mixed
from ibp_pp import coefficients
import csv

ROOT=Path(__file__).resolve().parents[1]

def components(z,digits=24,L=0,extra=0):
    """Stripped. L=log(mu^2/Q^2), Born normalized. Pass strings near an endpoint."""
    with mp.workdps(max(digits+18,len(str(z))+12,mp.dps)):
        v=mp.mpf(z)
        if not 0<v<1:raise ValueError('open interval')
        k=4*mp.zeta(3)-mp.mpf(55)/12-mp.mpf(L)
        ag,ps=mixed(v,digits)
        a,q,*_=coefficients(v)
        pp,ps=k*a-q,k*ag+ps
        ss=value(v,digits,extra=extra)
        return dict(pp=pp,ps=ps,ss=ss,subtotal=pp+ps+ss)

def colored(z,Nc=3,nf=5,L=0,digits=24):
    with mp.workdps(max(mp.dps,digits+18)):
        return ((mp.mpf(Nc)**2-1)/(2*Nc))**2*mp.mpf(nf)/2*components(z,digits,L)['subtotal']

def distribution(L=0):
    import sympy as s
    info=json.loads((ROOT/'results/abss_contact.json').read_text())['all_scale']
    def read(x):return s.sympify(x).subs(s.Symbol('L'),s.sympify(L))
    return {key:list(map(read,x)) if isinstance(x,list) else read(x) for key,x in info.items()}

def moments(L=0):
    """The three independent 6*z^(1+j)*(1-z) moments."""
    import sympy as s
    def get(key):return json.loads((ROOT/('results/'+key+'.json')).read_text())
    a,b,c=map(get,('ibp_moments','longps_moment','abmom_higher'))
    k=4*s.zeta(3)-s.Rational(55,12)-s.sympify(L)
    out=[]
    for j in range(3):
        def pp(key):return s.sympify(a['6z^(1+%d)(1-z)*'%j+key]['exact'])
        def ps(key):return s.sympify(b[key][j]['exact'])
        v=[k*pp('Q0')-pp('Q1'),k*ps('A_Pg')+ps('L_PS'),6*s.sympify(c[j]['total'])]
        out.append(dict(zip(('pp','ps','ss','subtotal'),map(s.expand,v+[sum(v)]))))
    return out

def run():
    with mp.workdps(48):
        rows=[]
        for z in (ROOT/'data/nine_z.txt').read_text().split():
            a=components(z,30)
            for_print={'z':z,**a,'Nc3_nf5_subtotal':a['subtotal']*40/9}
            rows.append({k:mp.nstr(v,28) if k!='z' else v for k,v in for_print.items()})
            print(z,rows[-1]['subtotal'],rows[-1]['Nc3_nf5_subtotal'])
        with (ROOT/'results/EEC_Abelian_secondary.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
        d=moments()
        (ROOT/'results/ab_secondary_moments.json').write_text(json.dumps(d,indent=2,default=str)+'\n')
        print(d[0]['subtotal'],d[0]['subtotal'].evalf(30))

if __name__=='__main__':run()
