from v20rb9_total import summary,root,json

def test():
    x=summary()
    assert json.loads(json.dumps(x,default=str))==json.loads((root/'results/v20rb9_total.json').read_text(encoding='utf8'))
    assert set(x['rows'])=={253,257,281,439,448,504,539,590,602} and x['records']==13579
    assert not x['pending']
    assert max(v['scaled_shift']for i,v in x['rows'].items()if i!=281)<4.e-15
    assert max(v['M1_relative']for i,v in x['rows'].items()if i!=281)<2.1e-16
    assert x['rows'][281]['scaled_shift']<3.7e-17 and x['rows'][281]['M1_relative']<1e-19
    z=json.loads((root/'results/v20rb9_check.json').read_text(encoding='utf8'))
    assert max(v['abs_error']for v in z['opposite'])<1.e-12
    assert max(v['relative']for v in z['common']['checks'])<1.e-12
    print('v20rb9 9 shapes, 13579 weighted rows and two interior kernel checks OK')

if __name__=='__main__':test()
