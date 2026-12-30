"""Restore both independent maximal-cut directions and join the 624 families."""
from v20rvjet_linear import *

def decimal(out):
    from mpmath import mp
    from v20jetone_exact import word_numeric
    from moments_euler import shuffle
    from functools import lru_cache
    U=out['K3q3_epsilon']
    syms={x for row in U.values()for v in row.values()for x in v.free_symbols}
    @lru_cache(None)
    def value(w):
        if not w:return mp.one
        if w[0]!=1 and w[-1]!=0:return word_numeric(w,405)
        D=shuffle((1,),w[1:])if w[0]==1 else shuffle(w[:-1],(0,))
        return -mp.fsum(int(z)*value(t)for t,z in D.items()if t!=w)/int(D[w])
    with mp.workdps(105):
        letters={'M':-1,'0':0,'1':1,'H':2}
        labels={x:tuple(letters[c]for c in str(x).removeprefix('G').removeprefix('x'))for x in syms}
        vals={x:s.Float(str(value(w)),100)for x,w in labels.items()}
    if syms:
        out['constant_definitions']=dict(scope='G(word; 1) uses dt/(t-letter), outer letter first, with shuffle regularization at 0 and 1.',words={str(x):v for x,v in labels.items()},decimal={str(x):str(v.evalf(85)) for x,v in vals.items()})
    return {c:{p:str(q.evalf(78,subs=vals))for p,q in v.items()}for c,v in U.items()}

def series_add(*terms):
    return {p:s.expand(sum(q*r[p]for q,r in terms))for p in P}
def complete33():
    L=fetch('v20jpent_lower33')
    R0=A3(fetch('v20jpent_rpole'));F0=A3(fetch('v20jpent_last'))
    for j in range(3):
        assert not residual(j,(1,2,4))
        if j!=1:assert not together0(residual(j,(1,0,-2)))
    F=tuple(map(s.Rational,(2,-3,1)))
    H=(s.S.One,-s.S.Half,s.S.Zero)
    sums={}
    for c,m,v in zip(PRIMARY,F,H):
        base=A3(L['contracted_A3_RV_b'][c])
        sums[c]=series_add((1,base),(m,F0),(v,R0))
    out=dict(scope='All 33 residual pentagons, including the two independent maximal-cut remainders. The field A3_RV_b is a sum in each color, not an attribution of the remainders to individual families.',
             families=L['partial_families'],A3_RV_b=sums)
    (results/'v20rvjet_complete33.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf-8')
def allcolors(candidate=False):
    complete33()
    out=build(('v20jpent_answer','v20rvjet_complete33'))
    assert not out['missing_families'] and len(out['K3q3_epsilon'])==6
    R=combinations()
    for key in ('FFF_plus_2FFA_plus_4FAA','FFF_minus_2FAA'):
        w=R[key]['weights']
        Y=add_projection(out['A3_RV_b'],w)
        assert Y==R[key]
    alt=build(('v20jpent_all48',))
    assert out['A3_RV_b']==alt['A3_RV_b']
    pole=out['A3_RV_b']['FAA'][-5]
    assert all(not Q[-6] for Q in out['A3_RV_b'].values())
    assert all(out['A3_RV_b'][c][-5]==w*pole for c,w in zip(PRIMARY,(2,-3,1)))
    if pole:
        assert candidate,('unexpected quintuple pole',pole)
        out['scope']='Candidate only. Nonzero b^-5 on the primary direction (2,-3,1).'
        out['unresolved_A3_RV_b_m5']=pole
    out['K3q3_epsilon_decimal']=decimal(out)
    return out
if __name__=='__main__':
    candidate='--candidate'in sys.argv
    out=allcolors(candidate)
    print(out['covered_count'])
    for c in PRIMARY:print(c,out['K3q3_epsilon'][c])
    name='v20rvjet_candidate.json'if candidate else 'v20rvjet_assembly.json'
    (results/name).write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf-8')
    (results/'v20rvjet_linear.json').write_text(json.dumps(combinations(),indent=2,default=str)+'\n',encoding='utf-8')

