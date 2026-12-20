"""Check the final K and spectrum tables without re-evaluating the angular periods."""
from pathlib import Path
from hashlib import sha256
import json
import sympy as sy

folder=Path(__file__).resolve().parents[1]/'results'
def table(name):return json.loads((folder/(name+'.json')).read_text('utf8'))
def coeff(t,j):return sy.sympify(t.get(str(j),'0'))
def run():
    tab=table('v20rfamix')
    assert tab['complete'] and tab['I']==[[7,13,15],[7,13,15,15]]
    assert tab['N']==1 and tab['powers']==list(range(-7,1))
    assert set(tab['values'])==set('0124')
    for name,hex0 in tab['sha256'].items():assert sha256((folder/name).read_bytes()).hexdigest()==hex0
    lo=table('v20rfamix_cert_expr')
    count=0
    for c,d in tab['values'].items():
        assert len(d['descendants'])==9 and len(d['high'])==10
        for j in tab['powers']:
            a=coeff(d['b'],j)
            h=sum(coeff(t,j)for t in d['high'].values())
            l=coeff(lo[c]['low'],j)
            assert not sy.expand(h+l-a)
            assert not sy.expand(sum(coeff(t,j)for t in d['descendants'].values())-l)
            assert not sy.expand(16*coeff(d['spectrum_b'],j)-a)
            if j<-4:assert not a
            if c in ('1','2'):
                p=coeff(tab['values']['0']['high']['angle3'],j)
                assert not sy.expand(p*sy.Rational(-3 if c=='1'else 1,2)-coeff(d['high']['angle3'],j))
            count+=1
    # The six FAf entries of the direct (7,15) output are a disjoint list.
    # Their separate contributions were available before the other colors.
    source=table('v20rfseven_blocks_direct')
    d4={k:r for k,r in source.items()if r['c']==4}
    groups={k:sum(r['counts'].values())for k,r in d4.items()}
    assert groups=={'e4_j13.4':54,'e04_j13.4':49,'e1_j13.4':54,
                    'e0_j13.4':163,'enone_j13.4':11,'e01_j13.4':49}
    for j in tab['powers']:
        y=sum(coeff(r['b'],j)for r in d4.values())
        assert not sy.expand(y-coeff(tab['values']['4']['descendants']['direct-7,15'],j))
    data=dict(colors=tab['colors'],slots=count,files_checked=len(tab['sha256']),
              direct_FAf_rows=sum(groups.values()),b_minus4={c:d['b']['-4']for c,d in tab['values'].items()})
    (folder/'v20rfamix_audit.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(data)
if __name__=='__main__':run()
