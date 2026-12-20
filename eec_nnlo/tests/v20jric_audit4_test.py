"""Exact cross-checks of the Mellin RV leading pole and fixed-angle finite parts."""
from fractions import Fraction as Q
from pathlib import Path
import json, gzip
from collections import Counter

R=Path(__file__).resolve().parents[1]/'results'
def read(k):return json.loads((R/f'{k}.json').read_text(encoding='utf8'))
def audit(k):return read('v20jric_audit4_'+k)
def test_links():
    info=audit('link')
    assert sum(info['exact'].values())==1444
    assert sum(info['differences'].values())==552*3-1444
    assert sum(info['mellin_rays_by_color_and_hard'].values())==311+85+465+129+418+120
    check=audit('scaleless');assert check['groups']==56 and check['rows']==2368
    count=Counter();groups=set()
    with gzip.open(R/'v20jric_audit4_linkdiff.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            c,N,det,key,p=json.loads(line)
            groups.add((c,tuple(N),tuple(det)))
            k=[[0,1],[0,2],[1,2]].index(det)
            soft=[i for i in N if i<8]
            assert soft in ([0,3],[0,1,3])
            assert key[1]==0
            active={i for i,l in enumerate(key[0])if i!=k and l<0}
            if k:active.add(0)
            assert len(active)<=1 and any(map(Q,p))
            count[c]+=1
    assert count==check['scaleless_by_color']=={'FFF':256,'FFA':614,'FAA':1498}
    assert len(groups)==check['groups']
def test_primary():
    data={
        'FFF':(103,146,'0','1/3',['3/4','-5/12','0'],'127/480','11/10'),
        'FFA':(329,614,'0','11/72',['-29/72','3/8','13/72'],'101/1440','119/90'),
        'FAA':(481,1497,'-15/16','-127/288',['1/72','-49/128','-83/1152'],'-2203/5760','-337/360')}
    for c,(terms,unit,total,pent,det,old,correction)in data.items():
        obj=audit(c);a=obj['by_N']
        assert obj['terms']==terms==len(audit('terms_'+c+'_full'))
        assert len(audit('terms_'+c))==unit
        assert sum(map(Q,a.values()))==Q(total)==Q(obj['A3_RV_b'])
        assert 16*Q(total)==Q(obj['K_b'])
        assert Q(a['013715'])==Q(pent) and 16*(Q(pent)-Q(old))==Q(correction)
        assert obj['detector_order']==['12','02','01']and obj['by_N_detector']['013715']==det
        assert {k:sum(map(Q,r))for k,r in obj['by_N_detector'].items()}=={k:Q(v)for k,v in a.items()}
        covered=set()
        for file in ('v20jrplain','v20jrrot','v20jreik','v20rvjet_box'):
            ref=read(file)
            N={''.join(map(str,n))for col,e,n in ref['families']if col==c}
            assert not N.intersection(covered)
            covered|=N
            assert Q(ref['A3_RV_b'][c]['-4'])==sum(Q(a.get(n,0))for n in N)
        assert set(a)-covered=={'013715'}
        for m,d in audit('num')[c].items():
            assert m in ('16','24','32')and d['terms']==unit
            assert d['max_error']<1e-12
            assert set(d['values'])==set(a)
            assert max(abs(d['values'][n]-float(Q(a[n])))for n in a)<1e-12
def test_extra():
    for label in ('3_9_11','3_10_11','3_11'):
        d=audit('i1_'+label)
        assert d['difference']=={str(i):'0'for i in range(-6,2)}and len(d['by_det'])==3
    b=audit('bulk')
    assert b['sum']==['0','-2','2']and b['selected33']==['2/3','34/9','-14/3']
    import sympy as s
    D,E=s.symbols('D E',positive=True)
    for n,values in audit('bulk2_FFF')['by_N_detector'].items():
        i,j,k=map(s.Rational,b[n])
        assert not s.cancel(sum(s.sympify(x,locals={'D':D,'E':E})for x in values)-i/D-j/E-k/(D*E))
    for c,v in zip(('FFF','FFA','FAA'),('17','-277/54','3029/216')):
        f=audit('fp')[c]
        assert f['by_N']['013715'][3]==v
        assert list(map(Q,f['sum']))==list(map(sum,zip(*(list(map(Q,row))for row in f['by_N'].values()))))
def test_third():
    import sympy as s
    for c,exact in zip(('FFF','FFA','FAA'),('0','-25/2','3092/15')):
        d=audit('compare3')[c]
        assert d['K3_analytic']==exact
        assert max(d['max_abs_difference_per_group'])<1e-10
        assert max(abs(x-float(Q(exact)))for x in d['K3_direct'])<1e-10
        raw=audit('other_'+c)
        assert set(raw['by_N'])|{'013715'}==set(audit('fp')[c]['by_N'])
        assert all(max(map(abs,p['diff']))<1e-10 for p in raw['comparisons'].values())
        p=read('v20rvjet_angular_audit_'+c)
        assert p['fp']==audit('fp')[c]['by_N']['013715'][3]
        assert max(map(abs,p['difference']['three']))<1e-10
        assert not s.expand(sum(s.sympify(x['K3_exact'])for x in raw['comparisons'].values())+s.sympify(p['analytic']['-3'])-s.Rational(exact))
if __name__=='__main__':
    test_links()
    test_primary()
    test_extra()
    test_third()
    print('RV four-pole audit, links, lower groups, cube and angular checks passed.')
