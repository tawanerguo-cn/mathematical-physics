"""Read-only v20 regression. Reassemble small-angle and back-to-back cuts from archived exact subresults."""
from pathlib import Path
import hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'build/lib'),str(ROOT/'src')]
from v20backsolve import *
def run():
    assert len(read('recovery')['tests'])==4 and all(not a['code'] for a in read('recovery')['tests'])
    U=read('closed')['colors']
    assert all(not exact(v)for a in U.values()for v in a['checks_through_finite'].values())
    print('v19 recovery x4, contact and jet matching x42',flush=True)
    from v20rjoin_check import spectra,test_hash
    from v20rjoin import test
    a=read('rjoin')
    assert test_hash(a)+test_hash(read('rfjoin'),True)==24
    spectra(a)
    for n in (-1,0):
        for c in COLORS:
            assert test(n,c)==a['coefficients'][str(n)][c]
    print('small-angle cuts x14, Laurent coefficients x504',flush=True)
    d=read('backsolve')
    g=read('backgamma_6')
    assert not g['missing'] and len(g['rows'])==415
    assert not any(v for _,_,_,h in g['rows'] for v in h)
    assert read('back_horizontal')['ct_vanish']==20
    assert all(len(v)==37 for v in read('backexc').values())
    for name,count in (('backrr_join',281),('backrv_join',251)):
        f=read(name)
        assert len(f['by_family'])==count and f['projection1']==f['projection2'] and not f['family_delta'] and f['complete']
        for k,h in f['sha256'].items():
            path=res/(k if k.startswith('v20')else 'v20'+k+'.json')
            assert hashlib.sha256(path.read_bytes()).hexdigest()==h,path
    assert direct_checks()==d['independent_d5']
    for n in (-1,0):
        for j in ((3,4,5)if n==-1 else(4,5)):
            assert d['solutions'][str(n)][str(j)]==calc(n,j)
    assert '3' not in d['solutions']['0'] and set(d['nlp_d3_verified_colors'])=={'FFf','Fff','S'}
    assert d['solutions']['0']['5']['nf5']=='-1327/270'
    assert d['solutions']['0']['4']['nf5']=='-6173/81'
    print('joint RR/RV faces, five reconstructed rows and separation of conditional terms',flush=True)
    assert read('backff_check')['N']==320 and read('backff_check')['all_v20closed_back_coefficients']
    assert read('rglobal_bounds')['examples'][2]['M']==67812
    assert read('nine')['complete'] and len(read('nine')['points'])==9
    assert read('hmomjoin')['checks']==14
    for k,h in read('cmnine_inputs')['hashes'].items():
        assert hashlib.sha256((res/f'v20{k}.json').read_bytes()).hexdigest()==h,k
    assert abs(read('cmjoin')['nf5']['total']-read('cmnine')['weighted']['direct'])<1e-8
    assert max(abs(x)for row in read('cmnine_check')['rows'].values()for x in row['difference'])<1.e-9
    print('Fff, C moment and nine angles: OK')
if __name__=='__main__':
    run()
