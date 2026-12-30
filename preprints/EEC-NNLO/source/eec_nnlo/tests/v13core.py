from v13integral import *
from v13cs import exact,coeff,classify,project
from v13local import ct,split,sample,inv,R
def main():
    mp.dps=40
    assert max(r.get('whole',0)+r.get('tail_error',0) for r in check())<2e-12
    for r in nested():assert max(r['regular_error'],r['transformed'])<1e-12
    w=pts('v13integral')
    assert len(w)==9
    for z,row in w.items():
        A=pts('v13cs')[z]
        assert A['mesh']['21']['poles_error']<.0016
        assert A['mesh']['21']['marked_error']<.00063
        assert row['regular_vs_minus_v10']<1e-14
        assert np.max(abs(np.array(row['coeff'])[:,0]/A['T0']-np.array([-4,-4,2,0,0])/3))<1e-12
    assert len(exact())==3
    a=angle(.5)
    assert np.max(abs(np.array(a['coeff'])-w[.5]['coeff']))<1.e-9
    v=series(coeff);v[4:,0]=0
    a=classify(.5,v,project(.5))
    assert np.max(abs(np.array(a['projected'])-pts('v13cs')[.5]['projected']))<1.e-9
    def get(tag):return json.loads((root/'results'/('v13'+tag+'.json')).read_text())
    assert max(get('wg')['local'].values())<1e-12
    for row in get('double')['rows']:
        if row['u']==1.e-9:assert row['scaled'][0]<4.e-5 and row['scaled'][1]<.006 and row['angular']<1.e-9
    data=get('spin')['rows']
    for tag,lim in [('coll',1.3e-5),('soft',8e-9),('joint',8e-8)]:
        assert max([r for r in data if r['tag']==tag][-1]['after'])<lim
    out=[]
    for j in range(4):
        M=inv(split(sample(),R(.38),R('1e-7'),R(.33)+j*np.arccos(R(-1))/2))
        out.append(ct(M)[0])
    a=get('local')['points']['coll']['1e-07']
    assert np.max(abs(np.mean(out,axis=0)/a['lift']-1))<1.e-10
    print('v13 CS, mapped CT, spin archive and disjoint double integrals pass')
if __name__=='__main__':main()
