"""Independent v17 raw-residue angular integrals by the current RR partition."""
from collections import defaultdict
import json,gzip
from decimal import Decimal as D,localcontext
from functools import lru_cache
from mpmath import mp
import sympy as s
import v17check as check
from v17corner import U,align,integrate,groupby
from v20ledger import files,parts,points,colors,results,read,write,number,su3,names

direct=('FFF','FFA','FAA','FFf','FAf')
orders={c:-3 if c.endswith('f')else -4 for c in direct}

def evaluate(expr):
    return D(str(s.N(expr,60)))
def exact(group,bank,fermion):
    A=groupby([q for q in bank if tuple(q[0])in group])
    R={c:integrate(A,c)for c in direct[:3]}
    G=[defaultdict(lambda:U.constant(0))for _ in range(2)]
    for e,ids,columns in fermion:
        if tuple(e) not in group:continue
        for col,u in columns.items():
            for j,v in enumerate(align(*u)):
                if v:
                    (n,d),poly=v
                    G[j][col,n,d]+=poly
    for col in direct[3:]:R[col]=integrate(G[0],col)+s.zeta(2)*integrate(G[1],col)
    return R

@lru_cache(None)
def moment(expr):
    if not expr:return s.Integer(0)
    return check.moment(expr)

def compare(tag,expressions):
    table=read(files[tag])if tag in files else read('v20ledger_answer')
    f={c:check.evaluator(expr)for c,expr in expressions.items()}
    worst=0
    for z in points:
        for c,fn in f.items():
            k=table['powers'].index(orders[c])
            ref=mp.mpf(table['values'][z].get(c,['0']*7)[k])
            pred=mp.mpf(str(s.N(moment(expressions[c]),60))) if z=='C_parameter' else check.at(fn,z)
            worst=max(worst,abs(pred-ref)/(1+abs(pred)))
    return mp.nstr(worst,8)

def combine():
    mp.dps=75
    G,P=names()
    with gzip.open(results/'v17beta.json.gz','rt',encoding='utf8')as f:bank=json.load(f)
    with gzip.open(results/'v17qbeta.json.gz','rt',encoding='utf8')as f:fermion=json.load(f)
    assert all(tuple(row[0])in G for row in bank+fermion)
    R={}
    for name in (*parts,'uncovered'):
        R[name]=exact({G[i]for i in P[name]},bank,fermion)
    R['covered']={c:check.simp(sum(R[k][c]for k in parts))for c in direct}
    R['all']={c:check.simp(R['covered'][c]+R['uncovered'][c])for c in direct}
    audit=read('v17audit')
    for c in direct:
        assert s.cancel(R['all'][c]-(-1)**abs(orders[c])*s.sympify(audit['formula'][c]))==0
        assert s.expand(moment(R['all'][c])-(-1)**abs(orders[c])*s.sympify(audit['C_parameter'][c]))==0
    checks={k:compare(k,R[k])for k in (*parts,'covered')}
    assert max(map(float,checks.values()))<1e-20,checks
    print('v17 filtered exact versus Laurent circles',checks,flush=True)
    for name in R:
        print(name,{c:str(moment(expr))for c,expr in R[name].items()},flush=True)
    write('v20ledger_exact',dict(scope='Direct raw v17 Schwinger projection split by v16 geometry, b=-epsilon. M=log(1-z).',b_power=orders,
        angular={k:{c:str(y)for c,y in q.items()}for k,q in R.items()},
        C_parameter={k:{c:str(moment(y))for c,y in q.items()}for k,q in R.items()},
        max_scaled_circle_comparison=checks,exact_sum_matches_v17audit=True))
    return R

def constraints(R):
    lo=read('v17check')
    dbl=read('v17check_double')
    cm=read('v17check_moment')
    assert colors==lo['colors']==dbl['colors']==cm['colors']
    covered=read('v20ledger_answer')['values']
    val={};difference={}
    for z in points:
        if z=='C_parameter':
            top=[[evaluate(s.sympify(x))for x in row]for row in lo['C_parameter']]
            low=[D(str(q))for q in cm['fine']]
            low[3:5]=[evaluate(s.sympify(x))for x in cm['fermion_exact']]
        else:
            top=[list(map(D,row))for row in lo['points'][z]['coeff']]
            low=list(map(D,dbl['points'][z]['value']))
        all_rr={c:[x,-y,d]for c,(x,y),d in zip(colors,top,low)}
        other={c:[x-D(covered[z][c][j])for j,x in enumerate(xs)]for c,xs in all_rr.items()}
        for c in direct:
            j=orders[c]+4
            exact0=moment(R['uncovered'][c]) if z=='C_parameter' else None
            ref=evaluate(exact0)if exact0 is not None else D(str(check.at(check.evaluator(R['uncovered'][c]),z)))
            assert abs(ref-other[c][j])/(1+abs(ref)) < D('1e-20')
        for dest,table in ((val,all_rr),(difference,other)):
            table['SU3_nf5']=su3(table)
            dest[z]={c:list(map(number,v))for c,v in table.items()}
    write('v20ledger_constraints',dict(scope='Full bare RR pole constraints in b=-epsilon; separate from the 86-family sum. Never add full RR to the covered subset.',
        powers=[-4,-3,-2],colors=colors,direct='All b^-4, FFf and FAf b^-3 checked from raw v17 quotient. Fff has no real tree. S first singularity is a simple pole.',
        inferred='Other b^-3 and all nonzero b^-2 use factorization and NLO inputs. C-parameter b^-2 FFF,FFA,FAA are numerical.',
        C_parameter_double_pole_max_chart_difference=max(abs(a-b)for a,b in zip(cm['fine'],cm['coarse'])),
        all_rr=val,uncovered_required=difference))
if __name__=='__main__':
    with localcontext()as dc:
        dc.prec=65
        constraints(combine())
