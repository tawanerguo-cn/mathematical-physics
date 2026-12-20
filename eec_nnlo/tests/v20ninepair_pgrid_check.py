"""Rebuild the mixed .99 sector sum, verify the direct checks and H5 separation."""
from v20ninepair_base import ROOT,single
if __name__=='__main__':single()
from hashlib import sha256
import json,numpy as np
from math import fsum
from v20threepoints import check
from v20ninepair_select import diagnostics
from v20nine import report

def read(name):
    return json.loads((ROOT/'results'/name).read_text(encoding='utf8'))

def run():
    d=read('v20ninepair_pgrid.json')
    pair=read('v20nine_pair.json')
    sha=sha256((ROOT/'results'/d['base_file']).read_bytes()).hexdigest()
    assert d['base_sha256']==sha
    h=pair['h4']['0.99']
    a=diagnostics(d,h,sha)
    assert a is not None
    b=h['grids']['10_7']
    w=np.array([16/3,12])
    prev=np.array(b['bulk'])
    f=np.array(h['faces']['64']['values'])
    c=np.array(h['ct']).sum(0)
    for t in a['trials']:
        n,m=t['order']
        g=d['grids'][f'{n}_{m}']
        raw=np.array(b['bulk'])
        for r in g['rows']:
            j=r['part']
            raw[j]=r['cell']
            if 'independent_fff'in r:
                x=r['independent_fff'];file=x['file']
                assert sha256((ROOT/'results'/file).read_bytes()).hexdigest()==x['sha256']
                check(x['diff'],r['cell'][0]-read(file)['bulk'])
        np.testing.assert_allclose(g['bulk'],raw,rtol=1.e-12,atol=1.e-10)
        v=(raw+f).sum(0)-c
        np.testing.assert_allclose(g['H4'],v,rtol=1.e-12,atol=1.e-9)
        delta=(raw-prev)[:,1:3]@w
        check(t['weighted_step'],float(delta.sum()))
        check(t['weighted_l1'],float(abs(raw-prev).sum(0)[1:3]@w))
        check(g['pair_NS_l1'],float(abs(delta).sum()))
        prev=raw
        print('grid',n,m,'FFA/FAA',v[1:3],'weighted step',t['weighted_step'],'L1',t['weighted_l1'])
    p=read('v20nine.json')['points']['0.99'];q=p['pair_H4_update']
    assert q['accepted']==a['accepted']
    shift=fsum(w[k]*(p['diagnostics'][col]['H4']-b['H4'][k+1])for k,col in enumerate(('FFA','FAA')))
    check(shift,q['applied_change'])
    check(shift,q['weighted_change']if q['accepted']else 0)
    raw=report(prefer='direct')['points']['0.99']
    check(raw['Born']['non_singlet'],p['direct_pair']['Born']['non_singlet'])
    for col in ('FFA','FAA'):
        check(raw['Born']['stripped'][col],pair['points']['0.99'][col]['total'])
    delta5=fsum(w[k]*p['direct_pair']['H5_comparison'][col]['matched_minus_direct']
                for k,col in enumerate(('FFA','FAA')))
    check(p['Born']['non_singlet']-raw['Born']['non_singlet'],shift+delta5)
    print('accepted',q['accepted'],'checks',q['checks'],'weighted shift H4',shift,'H5',delta5)
if __name__=='__main__':run()
