"""Regression of the exact moment transform and finite regulator. No physical summation inferred."""
from poly_v3 import *
from primary_match import massive
import loc3
import series3
import itertools
mp.dps=43
def check():
    # explicit moment/kinematic identities
    checks=0
    for n in (3,4,5):
        edges=sij(n)
        i=ctx(n).constant(1)
        for a,b in itertools.combinations(range(n),2):
            P=edges[a,b]*sum(q*q for q in edges.values())+edges[0,2]*edges[1,n-1]
            ref=reduce_pair(P,n,a,b)
            if n==5:
                for p in range(5):
                    if p not in [a,b]:assert ref==reduce_pair(P,n,a,b,p)
            for z in ('.07','.68'):
                assert abs(value((sum(edges.values())-1)*P,n,a,b,z))<mp.mpf('1e-39')
                checks+=1
        print('all labelled moment identities',n)
    for P,n in [(polysH(1,2,2),4),(polys(5,1,1,2),5)]:
        for i,j in [(0,1),(2,3)]:
            e=sij(n);r=list(range(n));r[i],r[j]=j,i
            assert P==P.compose(*(e[tuple(sorted((r[a],r[b])))] for a,b in e))
        d=weights(n,P)
        file,key=('v3_1_2_2','H') if n==4 else ('rr3_1_1_2_6','real')
        assert d==json.loads((ROOT/('results/'+file+'.json')).read_text())[key]
    print('both exchanges and exact saved coefficients',checks)
    err=0
    for j in (1,2,3,5,6,8,12):
        x,y=massmoment(j)
        diff=abs(mp.quad(lambda t:t**(j-1)*massive(t),[0,1])-rat(x)-rat(y)*mp.pi**2)
        err=max(diff,err)
    print('Mellin',err)
    assert err<mp.mpf('1e-35')
    for text in ('.12','.5','.7','.99'):
        z=mp.mpf(text)
        for l,h in ((2,2),(3,5),(6,6),(13,22)):
            a=mp.hyp2f1(l,l,l+h,z)
            assert abs(hypergeom(l,l+h,z,mp.dps)/a-1)<mp.mpf('1e-40')
        for j in (0,1,6,12):
            def fn(t):
                v=1-t;D=1-z*t;x=(1-z)*t/D;y=z*t*v/D
                return t*t*v*v/(2*D**3)*sum(m*S**j*(a/v+v/a+2*S/(a*v)) for a,S,m in ((x,y,1),(y,x,2)))
            val=mp.quad(fn,[0,.5,1])
            assert abs(val-born_power(z,j))<mp.mpf('1e-36')
        assert abs(loc3.evaluate(text)['A']-born_power(z,0))<mp.mpf('1e-34')
    print('integer Gauss functions and born powers')
    t=json.loads((ROOT/'results/series3.json').read_text())
    d=series3.fields('0.5')
    m=series3.regulated('0.5',series3.coefficients(2,2,2,2),d)
    row=t['points'][4]
    for k,v in m.items():
        assert abs(v-mp.mpf(row['regulated']['2222'][k]))<mp.mpf('1e-21'),k
    assert t['C_total'] is None and len(t['points'])==9
    try:series3.physical_total(.5)
    except NotImplementedError:pass
    else:raise AssertionError
    print('assembly and no missing colours silently zeroed')
if __name__=='__main__':check()
