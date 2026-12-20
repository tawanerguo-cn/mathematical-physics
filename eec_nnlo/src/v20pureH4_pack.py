"""Matched FFF H4 table at three angles with cell-by-cell convergence checks."""
from v20pureH4 import load,store,np,json


def assemble(z):
    mom=load(f'v20vvrest_mom_{z}_6_4')
    ct=np.array(mom['ct'])[:,0]
    faces=load('v20virt_pedge')[str(z)]['continuum']
    edges=np.array([f['edges']for f in faces])[:,:,0]
    exact=next(q for q in load('v20virt_gpl')['checks']if float(q['z'])==z)
    hard_ct=[float(exact[key][0].strip('[').split()[0])for key in ('soft','collinear')]
    assert np.max(abs(ct-hard_ct))<1e-12
    rows=[]
    if z==.5:
        ref=load('v20virt_psummary')
        for d in ref['runs']:
            x=np.array(d['cells'])[:,0]
            rows.append(dict(source=d['source'],order=[d['n'],d['m']],cells=x.tolist(),H4=d['H4'][0]))
    else:
        for n,m in [(8,4),(10,5)]:
            src=f'v20pureH4_{z}_{n}_{m}'
            d=load(src)
            x=np.array(d['cells'])
            assert np.max(abs(x-(np.array(d['raw'])-d['base']+edges[-1])))<1e-10
            stats=[t for q in d['rows']for t in q['audit']]
            rows.append(dict(source=src+'.json',order=[n,m],cells=x.tolist(),H4=d['H4'],
                             points=sum(q['total']for q in d['rows']),
                             mixed=sum(q['mixed']for q in d['rows']),
                             quad=sum(q['quad']for q in d['rows']),
                             audit_points=sum(t['n']for t in stats),
                             audit_sumabs=sum(t['sumabs']for t in stats)))
    for r in rows:
        assert abs(r['H4']-sum(r['cells'])+sum(ct))<1e-10
    for a,b in zip(rows,rows[1:]):
        diff=np.array(b['cells'])-a['cells']
        b.update(change=float(diff.sum()),change_sumabs=float(abs(diff).sum()),cell_change=diff.tolist())
    selected=rows[-1]['cells'].copy()
    differences=rows[-1]['cell_change'].copy()
    refinements=[]
    if z==.75:
        for src in sorted(store.glob('v20pureH4_sector_*.json'),
                          key=lambda p:tuple(map(int,p.stem.split('_')[-2:]))):
            extra=load(src.stem)
            part=extra['part']
            assert extra['z']==z and abs(extra['edge']-edges[-1,part])<1.e-12
            assert abs(extra['cell']-(extra['row']['value']-extra['base']+extra['edge']))<1.e-12
            differences[part]=extra['cell']-selected[part]
            selected[part]=extra['cell']
            refinements.append(dict(source=src.name,part=part,order=[extra['n'],extra['m']],
                                    cell=selected[part],change=differences[part],
                                    audit_sumabs=sum(t['sumabs']for t in extra['row']['audit'])))
    value=float(sum(selected)-ct.sum()) if refinements else rows[-1]['H4']
    bulk=sum(map(abs,differences))
    face=float(abs(edges[-1]-edges[-2]).sum())
    return dict(H4=value,ct=ct.tolist(),bulk_change_sumabs=bulk,refinements=refinements,
                selected_cells=selected,latest_change_by_sector=differences,
                face_change_sumabs=face,stability_scale=bulk+face,runs=rows,
                old_spectral_n6=mom['H4'][0],old_spectral_plain_n6=mom['H4_plain'][0])


def pack():
    obj=dict(scope='H4 alone in the matched Born-normalized a_s^3 C_F^3 dz density. Includes identical-quark exchange. No H3 or H5.',
             warning='Stability scale adds the most recent absolute change of each sector for bulk and face separately. Not a statistical or rigorous error bound.',
             points={str(z):assemble(z) for z in (.25,.5,.75)})
    (store/'v20pureH4.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return obj


if __name__=='__main__':
    for z,d in pack()['points'].items():print(z,d['H4'],d['bulk_change_sumabs'],d['face_change_sumabs'])
