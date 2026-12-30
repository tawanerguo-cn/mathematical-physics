"""Check current inputs, both normalizations, digitized bins and direct-route differences."""
from v20ninepair_base import single
if __name__=='__main__':single()
from v20nine import RES,report,check,COLORS,EM,NS,dot,Z,evaluate
from hashlib import sha256
import csv,json,math

def run(partial=False):
    tag='v20nine_progress'if partial else'v20nine'
    d=json.loads((RES/(tag+'.json')).read_text(encoding='utf8'))
    assert tuple(d['color_order'])==COLORS
    if not partial:assert d['complete'] and tuple(map(float,d['points']))==Z
    cov=d.get('weighted_three_covariance')
    if cov:
        assert tuple(cov['order'])==Z
        import numpy as np
        V=np.array(cov['matrix'])
        np.testing.assert_allclose(V,V.T,atol=1e-9)
        assert np.linalg.eigvalsh(V).min()>-1e-6
        # Directly reconstruct the independent LC column from every archived
        # Laurent vector, including the cross-angle block of common scrambles.
        lc_samples={}
        for z in cov['LC_angles']:
            row=d['points'][str(z)]
            name=row['sources']['FAA'].split('+')[0]
            r=json.loads((RES/(name+'.json')).read_text(encoding='utf8'))[str(z)]
            x=np.array(r['replicas'])
            v=x@np.array([r['scale']**k/math.factorial(k)for k in range(4,-1,-1)])
            check(v.mean(),r['LC_H5'])
            check(x[:,-1].mean(),r['LC_raw'])
            check(v.std(ddof=1)/len(v)**.5,r['LC_se'])
            check(x[:,-1].std(ddof=1)/len(v)**.5,r['LC_raw_se'])
            check(row['three_grid_diagnostics']['LC_raw_to_primary_NS'],3*(v.mean()-x[:,-1].mean()))
            if not z in (.25,.5,.75):lc_samples[z]=v
        for z,v in lc_samples.items():
            for y,w in lc_samples.items():
                check(cov['LC_or_direct_FAA'][Z.index(z)][Z.index(y)],np.cov(v,w)[0,1]/len(v))
        proof=RES/'v20np5fa_checks.json'
        if proof.exists()and len(lc_samples)==2:
            d2=json.loads(proof.read_text(encoding='utf8'))
            u=d2['outer_after_exchange']
            outer=list(lc_samples)
            assert u['order']==[[z,c]for z in outer for c in COLORS[:3]]
            J=np.kron(np.eye(2),np.array([[float(w)for w in EM[:3]]]))
            np.testing.assert_allclose(J@np.array(u['H5_covariance'])@J.T,
                V[np.ix_([Z.index(z)for z in outer],[Z.index(z)for z in outer])],rtol=1e-10,atol=1e-7)
            for z in outer:
                q=d['points'][str(z)]
                c=q['diagnostics']['FAA'];r=d2['points'][str(z)]['after_exchange']
                check(c['H5'],r['FAA_H5']);check(c['sem'],r['FAA_SE'])
                check(q['Born']['stripped']['FAA']-c.get('H4_shift',0),r['FAA_total'])
    for file,h in d['hashes'].items():
        assert sha256((RES/file).read_bytes()).hexdigest()==h,file
    with (RES/(tag+'.csv')).open(encoding='utf8',newline='')as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==2*len(d['points'])
    for row in rows:
        key=row['z'];norm=row['normalization'];x=d['points'][key];z=x['z']
        assert z==float(key)
        q=x[norm];s=x['lower']['Born_minus_total']
        for c in COLORS:
            check(q['stripped'][c],row[c])
            check(q['weighted'][c],float(row[c])*float(EM[COLORS.index(c)]))
            check(x['Born']['stripped'][c],x['routes'][c][x['sources'][c]])
        check(q['non_singlet'],dot(q['stripped'],NS))
        check(q['EM'],dot(q['stripped'],EM))
        check(q['EM']-q['non_singlet'],q['weighted']['S'])
        check(q['EM'],row['SU3_nf5_EM']);check(q['non_singlet'],row['SU3_nf5_NS'])
        check(x['Born']['non_singlet']-x['total']['non_singlet'],s)
        check(q['non_singlet']-x['direct_pair']['NS_shift'],row['direct_pair_NS'])
        if not partial:
            check(evaluate(z,norm),q['EM']);check(evaluate(z,norm,0),q['non_singlet'])
            check(evaluate(z,norm,direct=True),row['direct_pair_EM'])
        if z==.99:assert x['references']['AF']is None and not row['AF']
        else:check(x['references']['AF'][norm],row['AF'])
        if z==.5:
            a,b=x['references']['Fig1708_bins']
            check(abs(b['Born_v7']-a['Born_v7']),row['Fig1708_adjacent_gap'])
        else:assert not row['Fig1708_adjacent_gap']
        if norm=='Born':
            check(x['direct_pair']['Born']['non_singlet'],row['direct_pair_NS'])
            if cov:
                j=Z.index(z)
                check(float(row['weighted_three_scramble_SE'])**2,V[j,j])
            if 'exchange_update'in x:
                u=x['exchange_update']
                for i,c in enumerate(('FFF','FFA')):
                    if c not in u['inputs']:continue
                    a=u['inputs'][c]
                    check(a['input']+a['applied'],u['exchange']['total'][i])
                    if a['state']=='corrected':check(a['applied'],0.)
                    if a['state']=='legacy':check(a['applied'],u['exchange']['shift'][i])
            print(z,'sources',x['sources']['FFA'],x['sources']['FAA'],flush=True)
    print('verified',len(rows),'rows and',len(d['hashes']),'sources')
if __name__=='__main__':
    import sys
    run('--partial'in sys.argv)
