"""Integrate the Mellin audit certificates and test the annihilator on independent RR principal parts."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import json
from v20input import results

def read(s):return json.loads((results/f'v20{s}.json').read_text(encoding='utf8'))
def coef(rows,c,k):
    return sum((F(r)*m**(k-j)/factorial(k-j)for col,m,j,r in rows if col==c and j<=k),F())

def run():
    out={}
    for c in ('UV','RR','RV'):
        orig=read('backfan_'+c);raw=read('backfan_faces_'+c)
        j=3+int(c!='UV')
        O={(m,n):v for m,n,v,i in orig['orders']}
        R={(m,n):v for m,n,v in raw['orders']}
        all_={1:1}
        for m in range(2,11):
            d=max((min(R.get((m,n),0),max(0,O.get((m,n),0)-int(n>=3 and m==j+1)))for n in range(-3,6)),default=0)
            if d:all_[m]=d
        out[c]=dict(negative=orig['negative_rays'],general_b_multiplicity=all_)
    assert out['RR']['general_b_multiplicity']=={1:1,3:4,4:1,5:2,6:1,7:1,9:1}
    assert out['RV']['general_b_multiplicity']=={1:1,2:3,3:3,4:1,5:1,6:1,7:1}
    assert out['UV']['general_b_multiplicity']=={1:1,2:3,4:1}
    for c in ('UV','RR'):
        assert not read('backfan_match_'+c)['bad']
    assert all(not p for p,q in read('backfan_uvfour')['rational'])
    assert all(not p for c,t,(p,q)in read('backfan_five')['rational'])
    assert all(v=='0'for v in read('backfan_fiveC')['residues'].values())
    assert [k for k,n,d,r,w in read('backfan_fiveB')if r]==[[2,0],[2,1]]
    six=read('backfan_six')
    assert len(six['matched'])==45 and not six['extra'] and not six['missing']
    assert all(not p for c,(p,q)in six['rational'])
    assert len(read('backfan_seven_reduce'))==10
    four=read('backfan_four')
    assert all(not p for c,n,(p,q) in four['rational']if n<0)
    m4={c:str(F(p[0])/F(q[4]))for c,n,(p,q) in four['rational']if p}
    assert m4=={0:'-1/3',1:'-1',2:'-13/12'}
    out['rr_nlp']=dict(multiplicity={1:1,3:4,4:1},m4_bminus4=m4)
    P=[-81,189,-162,66,-13,1]
    nlp=read('backrr_join')
    assert nlp['complete']and nlp['projection1']==nlp['projection2']
    v=nlp['projection1']
    lp=read('backrr_lead')['log']
    out['independent_top']={}
    for c in ('FFF','FFA','FAA','FFf','FAf','Fff','S'):
        r=[coef(v['log_raw'],c,k)for k in range(6)]
        s=[coef(lp,c,k)for k in range(6)]
        y=[u+2*w for u,w in zip(r,s)]
        assert -factorial(5)*r[5]==F(v['direct_b0'].get(c,0))
        for a in (r,s,y):assert not sum(P[k]*factorial(k)*a[k]for k in range(6))
        out['independent_top'][c]=dict(xi_nlp=[str(u)for u in r],xi_lp=[str(u)for u in s],y_nlp=[str(u)for u in y])
        print(c,r[-1],s[-1],y[-1])
    out['P_ascending']=P
    out['top_convention']='[b^(k-5) log^k] for k=0..5 from backrr_join and backrr_lead. y_nlp is for E. xi_nlp and xi_lp are for z^3 E.'
    (results/'v20backfan_report.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
