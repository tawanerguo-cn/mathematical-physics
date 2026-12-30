"""Check the assembled H4 ledger directly against its separate components."""
from decimal import Decimal as D, localcontext
from math import fsum,isclose
from v20cm4 import read,pack,COLS

def main():
    t=read('v20cm4')
    assert pack(t['primary'],t['previous'],t['cross'])==t
    assert t['primary']=='5_3_log'and t['split_tangential_faces']
    D0=read('v20cm4_exact')['decimal']
    C=read('v20cm4_poles')['contours'][-1]
    assert C['orders']==[28,11]
    assert len(C['cells'])==32
    source=read('v20cm4_body_5_3_log')
    high=read('v20cm4_arb_5_3_log')
    assert len(source['cells'])==len(high['cells'])==32
    assert all(x['key']==y['key']for x,y in zip(source['cells'],high['cells']))
    assert source['hard']==60000 and t['runs'][t['primary']]['arb_rechecks']==420
    with localcontext()as c:
        c.prec=51
        for j,colour in enumerate(COLS[:6]):
            core,rad=t['debit']['sum'][j].strip('[]').split(' +/- ')
            exact=D(D0[-1][j])
            assert abs(exact-D(core))<=D(rad)+D(10)**exact.as_tuple().exponent
            a=fsum(x['total'][j]for x in source['cells'])
            b=fsum(z[j]for x in high['cells']for z in x.get('deltas',[]))
            f=fsum(x[-1][j]for x in C['cells'])
            result=fsum([a,b,f,-float(exact)])
            assert abs(result-t['runs'][t['primary']]['H4'][j])<1.e-9
            if colour!='Fff':assert abs(result-t['H4'][colour])<1.e-9
            else:assert abs(result-t['H4'][colour])<.4 and t['Fff']['H5']=='0'
            for k in range(4):
                raw=fsum(x[k][j]for x in C['cells'])
                assert abs(raw-float(D0[k][j]))<3.e-4
    assert t['S']['H4_global_minus_local']==-t['S']['H5_global_minus_local']
    for k,z in t['runs'].items():
        for j in range(6):
            assert isclose(z['raw'][j],fsum(u[j] for u in z['groups_before_debit']),abs_tol=2.e-9)
    print('H4 table checks passed',t['H4'])
if __name__=='__main__':main()

