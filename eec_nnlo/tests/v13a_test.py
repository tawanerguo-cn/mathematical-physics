from v13a import symbolic,rays,ROOT,json,mp,boundary
def test_v13a():
    data=json.loads((ROOT/'results/v13a.json').read_text())
    assert data['symbolic']==symbolic()
    assert data['direct']['n']==128 and max(data['direct']['maximum'])<1.e-11
    rows=rays()
    for name,lines in rows.items():
        for a,b in zip(lines,data['rays'][name],strict=True):
            assert max(abs(x-y)/(1+abs(y)) for x,y in zip(a,b,strict=True))<1.e-13
    for name in ('soft','collinear','joint','Ssmall','Lsmall','ysmall'):
        assert abs(rows[name][-1][-2])<1e-7
    assert abs(rows['collinear'][-1][4])>.1
    assert abs(rows['soft_cap'][-1][-2])>1.e14
    assert abs(rows['soft_cap'][-1][-1])<1
    with mp.workdps(40):
        I=data['integrals']
        assert max(abs(v-.168200441080444) for v in boundary(32)+sum(I['upper_shift_24_48_80'],[]))<2e-14
        m=lambda k:mp.mpf(I[k])
        assert abs(m('high_q_soft')-m('high_q_numerical'))<mp.mpf('1e-33')
        assert abs(m('collinear_Xt')-m('series140'))<mp.mpf('1e-35')
        assert abs(m('collinear_Xt')-I['direct_Xt'])<mp.mpf('3e-14')
        assert abs(m('soft_total')-m('high_q_soft')+mp.mpf('19.261989320201559714062271406342435'))<mp.mpf('1e-30')
        assert abs(m('collinear_log_coefficient_before_minus_1_over_16')-mp.mpf('9.434689420415845'))<mp.mpf('1e-15')
if __name__=='__main__':
    test_v13a()
    print('A40 high-q faces, nine joint limits and integral archive passed')
