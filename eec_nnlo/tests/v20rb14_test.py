from v20rb14_total import summary,root,json

def test():
    obj=summary()
    assert json.loads(json.dumps(obj,default=str))==json.loads((root/'results/v20rb14_total.json').read_text(encoding='utf8'))
    assert {54,83,138,179,302,379,384,497}<=set(obj['rows'])
    assert sum(obj['rows'][i]['count']for i in (54,83,138,179,302,379,384,497))==9099
    assert sum(obj['rows'][i]['count']for i in (127,585))==2365
    assert sum(obj['rows'][i]['count']for i in (361,367))==4612
    assert obj['rows'][243]['count']==2440
    assert set(obj['rows'][243]['b'])=={'FFF','FFA','FAA','FAf'}
    assert obj['rows'][335]['count']==2212
    assert set(obj['rows'][335]['b'])=={'FFF','FFA','FAA'}
    assert len(obj['rows'])==14 and obj['records']==20728 and not obj['pending']
    for i in (243,335):
        merged=json.loads((root/f'results/v20rb14_{i}.json').read_text(encoding='utf8'))
        acc={}
        cnt=0
        for g,path in zip(merged['groups'],merged['group_files'],strict=True):
            d=json.loads((root/'results'/path).read_text(encoding='utf8'))
            cnt+=d['records']
            assert not acc.keys()&d['values']['0.5'].keys()
            acc.update(d['values']['0.5'])
            assert d['settings']==merged['settings']
            if i==335:
                old=json.loads((root/f'results/v20rb14_{i}_{g}.json').read_text(encoding='utf8'))
                assert old['values']==d['values']
                assert d['scaled_shift']['sum']<old['scaled_shift']['sum']
        assert cnt==obj['rows'][i]['count'] and acc==obj['rows'][i]['b']
    d=json.loads((root/'results/v20rb14_D.json').read_text(encoding='utf8'))
    assert max(max(v['scaled'])for v in d['checks']if v['n']==72)<2e-14
    y=json.loads((root/'results/v20rb14_Dshift.json').read_text(encoding='utf8'))
    assert len(y['checks'])==24 and max(q['relative']for q in y['checks'])<3e-14
    grid=json.loads((root/'results/v20rb14_grid_335_0.json').read_text(encoding='utf8'))
    assert grid['code']=='335_0' and len(grid['scaled'])==10
    assert max(grid['scaled'].values())<6e-16
    assert 'FFF/C_parameter'in grid['scaled']
    assert max(obj['rows'][i]['scaled_shift']for i in obj['rows'])<1e-10
    assert max(obj['rows'][i]['M1_relative']for i in obj['rows'])<1e-10
    z=json.loads((root/'results/v20rb14_check.json').read_text(encoding='utf8'))
    for x in ('0.27','0.5','0.71'):
        v=[max(c['relative'])for c in z['checks']if c['x']==x]
        assert v[0]>v[1]>v[2] and v[2]<3e-11
    print('v20rb14',len(obj['rows']),'shapes,',obj['records'],'rows. Seven interior kernels verified.')
if __name__=='__main__':test()

