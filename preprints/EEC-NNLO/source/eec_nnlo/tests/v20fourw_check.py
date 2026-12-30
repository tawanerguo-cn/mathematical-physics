"""Fast archive test for both W routes, the color order and the two
independently known pole orders. No multidimensional samples are used."""
from v20fourw_pack import data,max_abs,max_rel,rows,pack,colors,R,res
from v20fourw_gauss import get
from v20fourw_t import getweights

def test():
    for j,num in ((0,6532),(5,7088),(1,7872)):
        q=get(j)
        assert len(q['letters'])==10 and len(q['names'])==26
        assert len(q['matrix'])==num
        for i,v,s,c in q['matrix']:assert 0<=i<260 and 0<=v<260
    n=0
    for c in range(6):
        weights=getweights(c)
        for j,r in weights.items():
            assert j in ('0','1','5')
            for key,u,w in r:
                n+=1
                assert 0<=key<260 and u and w
                assert all(v[0]==0 and v[-1]<=4 for v,q in u)
                assert all(v[0]==0 and v[-1]==0 for v,q in w)
    assert n==1035
    ref=data('v20fourw')
    assert ref['names']==colors and ref['raw_powers']==[-2,-1,0,1,2]
    assert len(ref['points'])==9
    assert ref['points']==pack()['points']
    assert ref['max_high_scaled']<1.e-7 and ref['max_double_scaled']<1.e-7
    assert ref['max_singlet_abs']<1.e-5
    a=rows(data('v20fourw_finite_1_2_54'))
    p=rows(data('v20fourw_transport_1_2_62'))
    q=rows(data('v20fourw_fast_1_2_48'))
    r=rows(data('v20fourw_finite_1_2_42'))
    assert max_abs(a,p)<4.e-18
    assert max_abs(a,q)<5.e-11 and max_abs(a,r)<5.e-11
    for v in ref['points'].values():
        assert len(v['regular'])==6
        assert len(v['raw'])==6 and len(v['g1W'])==6
        assert all(len(q)==5 for q in v['raw'])
    print('period coefficients',n,'half-angle max errors',max_abs(a,p),max_abs(a,q),max_abs(a,r))
if __name__=='__main__':test()
