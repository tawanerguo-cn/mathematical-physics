from v12a import proof,rays,ROOT,json
def test_v12a():
    data=json.loads((ROOT/'results/v12a.json').read_text())
    assert proof()==data['symbolic']
    assert data['direct']['n']==128 and max(data['direct']['errors'])<2.e-13
    v=rays()
    for name,rows in v.items():
        for a,b in zip(rows,data['rays'][name]):
            assert max(abs(x-y)/(1+abs(y)) for x,y in zip(a,b))<1.e-12
    for key in ['gg','Ksoft','S_gg','L_gg','l_wedge','l_soft']:
        assert abs(v[key][-1][-1])<1.e-6
    for key in ['r_l','r_l_gg']:
        assert abs(v[key][-1][2])>1.e29 and abs(v[key][-1][3])<12
    assert abs(v['l_soft'][-1][3])>4
if __name__=='__main__':
    test_v12a()
    print('A40: numerator, residues, eight joint rays and callback archive passed')
