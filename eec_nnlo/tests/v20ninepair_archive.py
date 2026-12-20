"""Reassemble the side-angle table from replica means. No archive writes."""
from v20ninepair_base import single
if __name__=='__main__':single()
import json,math
import numpy as np
from v20ninepair import read,SIDES,summary,COLORS,refs,TAGS
from v20threepoints import check
from scipy.integrate import quad

def run(partial=False):
    d=read()
    l=2*math.log(2)-1
    def g(t):
        # h(t)-theta(1-t), divided by t. Continuous within each interval.
        return -l/2-(1-l)*t/4+(1/t if t>=1 else 0)
    assert abs(quad(g,0,2,points=[1])[0])<2e-14
    seeds=set()
    for z in SIDES:
        key=str(z)
        if key not in d['points']and partial:continue
        a=d['points'][key];h=d['h4'][key]
        cfg=d['runs'][key]['config']
        assert cfg['z']==z and refs(z)==cfg['refs'] and list(COLORS)==d['colors']
        assert list(COLORS)==h['colors']
        for typ in ('Q','FFA','FAA'):
            for tag in TAGS:
                for j,r in enumerate(d['runs'][key][typ][tag]):
                    if r['seed']in seeds or r['ori']!=j%2:raise ValueError((z,typ,tag,j))
                    seeds.add(r['seed'])
        g=h['grids']['_'.join(map(str,h['best']))]
        assert len(g['rows'])==6 and [r['part']for r in g['rows']]==list(range(6))
        tmp=(np.array(g['bulk'])+h['faces'][str(g['face_order'])]['values']).sum(axis=0)-np.array(h['ct']).sum(axis=0)
        np.testing.assert_allclose(tmp,h['H4'],rtol=5.e-13,atol=1.e-8)
        summary(d,z)
        b=d['points'][key]
        for i,c in enumerate(('FFA','FAA'),1):
            r=a[c]
            check(r['H4'],h['H4'][i])
            check(r['H5'],r['B']+r['Qpair']+r['shift'])
            check(r['total'],r['H3']+r['H4']+r['H5'])
            check(r['total'],sum(r['profiles'].values())/2)
            if 'batches'in r and r['diagnostics']['B']['replicas']%4==0:check(r['total'],sum(r['batches'])/2)
            for p in ('Q','B'):
                t=r['diagnostics'][{'Q':'Qpair','B':'B'}[p]]
                ix=[1,3,4]if p=='Q'else[7,8,9]
                np.testing.assert_allclose(np.array(t['all']['mean'])[ix]-cfg['refs'][p][i-1],r[p+'_residual'])
            for name in ('total','H3','H4','H5','B','Qpair','scramble_se','profile_gap','prefix'):
                check(r[name],b[c][name])
            metrics=b[c]
            def pole(k):
                return max(abs(x/y)for x,y in zip(metrics[k+'_residual'],metrics[k+'_residual_se'])if y)
            print(z,c,'total SE pair gap batch gap peak max pole ratio Q B',
                *[round(x,3)for x in (metrics['total'],metrics['scramble_se'],metrics['profile_gap'],
                   metrics['double_batch_gap'],metrics['diagnostics']['B']['max_point_full_mean'],pole('Q'),pole('B'))],flush=True)
        for name in ('total','scramble_se','qpair_mean_cov'):check(a['weighted'][name],b['weighted'][name])
        check(a['weighted']['total'],16/3*a['FFA']['total']+12*a['FAA']['total'])
        print(z,'checked',h['best'],cfg['qbits'],cfg['bbits'],cfg.get('faa_bits',cfg['bbits']),flush=True)
    print('disjoint scramble seeds in the current stages',len(seeds))
if __name__=='__main__':
    import sys
    run('--partial'in sys.argv)
