"""Check the independent benchmarks, color bookkeeping, raw projected
tables and live evaluator at an off-grid angle. No production table writes."""
from v20four import root,combine,three,raw,np,json,names

def data(tag):
    return json.loads((root/'results'/f'{tag}.json').read_text(encoding='utf-8'))
def scaled(x,y):
    return float(np.max(abs(x-y)/(1+abs(y))))
def run():
    main=data('v20four')
    assert main['names']==names
    angles=main['points']
    assert len(angles)==9
    v19={tag:data('v19'+tag)['points'] for tag in ('insert','col','extend')}
    ref=data('v17check_double')['points']
    def read(table,z):
        return next(v for k,v in table.items()if k!='C' and float(z)==float(k))
    double=[]
    for x,row in angles.items():
        B=np.array(row['raw'])
        c=np.array(read(v19['col'],x)['values'],float)
        o=read(v19['insert'],x)
        d=np.array(o['D'],float)
        j=np.array(read(v19['extend'],x)['values'],float)
        R=combine(B,o['O'],c)
        np.testing.assert_allclose(R[:,2:],row['regular'],atol=1.e-10,rtol=1.e-12)
        check=R[:5,2]+d[:,2]+c[:,2]+j[:,0]
        expected=np.array(read(ref,x)['value'][:5],float)
        double.append(float(np.max(abs(check-expected))/(1+d[0,0]/2)))
        assert np.max(abs(B[5,:3]))<1.e-13
    # Same diagnostic resolution as v11residual. The near-back-to-back
    # quadrature changes nonmonotonically with n; this is not an error bound.
    assert max(double)<1.e-3
    assert abs(max(double)-main['max_double_scaled'])<1.e-13
    assert main['max_singlet_pole_scaled']<2.e-6
    assert main['max_nlo_scaled']<1.e-3
    moment=data('v20four_cm32')['points']['14']
    assert abs(moment['volume_error'])<1.e-9
    assert abs(moment['exchange_difference'])<1.e-9
    assert np.max(np.abs(moment['double_difference']))<5.e-5
    coarse=data('v20four_cm')['points']['14']
    diff=scaled(np.array(coarse['regular']),np.array(moment['regular']))
    assert diff<.001
    a=raw(.37,6)
    b=raw(.37,6,tiny=1.e-11)
    endpoint=scaled(a,b)
    assert endpoint<1.e-7
    print('nine angles: max double error / (1+T)',max(double))
    print('C: 26/32-chart scaled change',diff,'endpoint test at .37',endpoint)
if __name__=='__main__':run()
