"""Independent direct pentagon sources after the crossed-pole repair."""
from v20rvjet_assembly import fetch, A3, P, PRIMARY
from v20rvjet_scalar import rows
import sympy as s

def add(rows):
    rows=list(rows)
    return {p:s.expand(sum(s.sympify(t.get(str(p),'0'))for t in rows)) for p in P}
def direct(tags):
    rows=fetch(tags)
    assert all(t['bad']==[]and '1'in t['b']for t in rows.values())
    return add(t['b']for t in rows.values())
def ten(low):
    raw={c:{tuple(k):s.Rational(q)for k,q in pol}for c,e,n,pol in rows()if e==(3,5,10)and n==(0,1,3,7,15)}
    extra=fetch('v20rvjet_direct_FFF_3_5_10')
    assert set(extra)=={'0_','0_1','1_','1_0','2_','2_0','2_1','2_01'}
    bare=add(t['b']for t in extra.values())
    name='v20rvjet_tailE_single_FFF_3_5_10'
    assert set(fetch(name))=={'0_2','1_1','1_2','2_2'}
    tail=direct(name)
    for c,m in zip(PRIMARY,(2,-3,1)):
        assert raw[c]=={k:m*v for k,v in raw['FAA'].items()}
        row,=[r for r in low if r['color']==c and r['E']==[3,5,10]]
        base=A3(row['A3_RV_b'])
        D=[s.expand((bare[k]-tail[k])*s.Rational(m,2)-base[k])for k in P]
        assert not any(D),(c,D)
def verify():
    low=fetch('v20jpent_lower33')['terms']
    ten(low)
    for c in PRIMARY:
        for twice in ((False,)if c=='FFF' else (False,True)):
            tag='double' if twice else ''
            raw='v20penraw_'+tag+('Fall' if c=='FFF' else c)
            cut='v20penraw_cut'+tag+c
            ids=[[3,3,11]]if twice else [[3,11],[3,9,11],[3,10,11]]
            assert all(t['es']==ids for t in fetch(raw).values())
            assert all(t['es']==ids for t in fetch(cut).values())
            pieces=[r['A3_RV_b']for r in low if r['color']==c and r['E']in ids]
            assert len(pieces)==len(ids)
            a,b,d=direct(raw),direct(cut),add(pieces)
            assert all(not s.expand(a[j]-b[j]-d[j])for j in P)
    extra=fetch('v20rvjet_direct_FFF_3_6_9')
    assert set(extra)=={'0_','0_2','1_','1_0','1_2','1_02','2_','2_0'}
    for t in extra.values():
        assert t['E']==[3,6,9] and t['c']=='FFF'and t['weight']<=7
        assert set(map(int,t['b']))==set(P)
    raw={c:{tuple(k):s.Rational(q)for k,q in pol}for c,e,n,pol in rows()if e==(3,6,9)and n==(0,1,3,7,15)}
    calc=add(t['b']for t in extra.values())
    for c,m in zip(PRIMARY,(4,-4,1)):
        assert raw[c]=={k:m*v for k,v in raw['FAA'].items()}
        row,=[r for r in fetch('v20jpent_answer')['terms']if r['color']==c and r['E']==[3,6,9]]
        assert {k:s.expand(v*s.Rational(m,4))for k,v in calc.items()}==A3(row['A3_RV_b'])
        ang=fetch('v20rvjet_angular_audit_'+c)
        exact=A3(fetch('v20jpent_all48')['A3_RV_b'][c])
        assert all(s.sympify(ang['analytic'][str(k)])==16*exact[k] for k in (-4,-3))
        assert max(abs(r)for r in [ang['difference']['four'],*ang['difference']['three']])<2e-11
    print('11 crossed families, 3 E=(3,6,9) and 3 E=(3,5,10) families agree through epsilon^1, all three N=013715 high-pole tests pass')
if __name__=='__main__':verify()

