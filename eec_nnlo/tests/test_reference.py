"""Fast, offline regression of the independent fixed-order samples."""
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from reference_reduce import RAW,OUT,SERIES,read_hist,reduce
import reference_local

def test_histogram_conventions():
    for order,(name,_,_) in SERIES.items():
        bins,moms=reduce(order,'eec'),reduce(order,'moms')
        np.testing.assert_allclose(np.mean(bins[name+'_avg']),moms[name+'_moment'][0],rtol=1e-8)
        for kind,d in [('bins',bins),('moments',moms)]:
            data=np.genfromtxt(OUT/f'reference_{order}_{kind}.csv',delimiter=',',names=True)
            for key,value in d.items():
                np.testing.assert_allclose(data[key],value,rtol=1e-12)
    for order in ('lo','nf'):
        data=np.genfromtxt(OUT/f'reference_{order}_comparison.csv',delimiter=',',names=True)
        val=SERIES[order][0]
        expected=(data[val+'_avg']-data['analytic_avg'])/data[val+'_err']
        np.testing.assert_allclose(expected,data['pull'],atol=1e-8)
        assert max(abs(expected))<3 and max(data['quadrature_change'])<2e-6

def test_shortcut():
    for channel,seed in [('RV',321),('VV',43)]:
        for mode in ('eec','moms'):
            base=read_hist(RAW/'smoke',seed,channel,mode)
            fast=read_hist(RAW/'run'/'results',seed,channel,mode)
            if channel=='RV':
                np.testing.assert_array_equal(base,fast)
            else:
                np.testing.assert_allclose(base[:,0],fast[:,0],rtol=1e-7)

def test_collinear_local():
    data=reference_local.check()
    for row in data[6::7]:
        assert abs(row[-2]+.5)<1e-4 and abs(row[-1])<1e-6
        assert abs(row[5])>.08 and abs(row[6])>.08

def test_digitized_sanity():
    d=np.genfromtxt(OUT/'reference_1708_digitized.csv',delimiter=',',names=True)
    assert np.sum(np.isfinite(d['C_Fig1']))==95
    assert np.nanmedian(abs(d['A_Fig1']/d['A_analytic']-1))<1e-4
    assert np.nanmedian(abs(d['B_Fig1']/d['B_analytic']-1))<.005
    assert np.all(d['z_lo']<d['z_hi']) and np.all(np.diff(d['z_lo'])>0)
    d2=np.genfromtxt(OUT/'reference_1603_digitized.csv',delimiter=',',names=True)
    assert np.isnan(d2['Fig6_weighted_C'][0]) and np.all(d2['Fig6_error_bar'][1:]>0)

def test_vv_projection():
    import csv,json
    with (OUT/'reference_vv.csv').open() as table:
        rows=list(csv.DictReader(table))
    series=json.loads((OUT/'amplitude_qqg_angles.json').read_text())['points']
    assert len(rows)==63
    assert {row['layer'] for row in rows}==set('ABCDEFS')
    for row in rows:
        target=next(v for k,v in series.items() if float(k)==float(row['z']))
        x=float(target[row['layer']]['series'])
        y=float(row['r8_32'])
        assert abs(y-x)<1e-9*abs(x)
        parts=sum(float(row['r8_32_'+k]) for k in ('F20','F11','FR'))
        assert abs(parts-y)<5e-11
        assert float(row['orig_rel_diff'])<1e-5

    with (OUT/'reference_vv_moments.csv').open() as table:
        m=list(csv.DictReader(table))
    assert all(abs(8*float(r['F'])-float(r['VV_Cff']))<1e-11 for r in m)
    k0=[r for r in m if int(r['k'])==0 and float(r['y0'])>0][-1]
    ns=reduce('ns_pilot','moms')
    assert abs(ns['VV_moment'][0]-float(k0['VV_NS_SU3_nf5']))<2*ns['VV_err'][0]
    with (OUT/'reference_vv_singlet.csv').open() as table:
        s=list(csv.DictReader(table))[-1]
    assert abs(float(s['gap_JMS']))<1e-7
    assert abs(float(s['open'])+float(s['delta0'])-float(s['inclusive']))<1e-12

if __name__=='__main__':
    test_histogram_conventions()
    test_shortcut()
    test_collinear_local()
    test_digitized_sanity()
    test_vv_projection()
    print('EERAD3 histogram, kernel, collinear and digitization checks passed')
