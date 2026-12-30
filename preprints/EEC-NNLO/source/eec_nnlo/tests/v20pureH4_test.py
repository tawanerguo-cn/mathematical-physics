"""Cross-check projected amplitudes, matching surfaces and archived totals."""
from v20pureH4 import one_color,project,grids,full_box,load,store,np,json
from v20pureH4_pack import assemble
from v20vvrest_fast import kernel
from v20virt_pedge import edge
from v20vvrest_mom import faces,load_kernel


def check_local():
    points=[];difference=[]
    ex=(1.14,1.02,1.64)
    for z in (.25,.5,.75):
        for part in range(6):
            arrays,w=grids(z,part,5,3,ex)
            S,W,C=full_box(z,part,*arrays)
            points.extend((S[2,3,2,1],S[1,1,2,3]))
            extra=C[...,0]-faces(z,part,arrays)[...,0]
            difference.append(abs(np.sum(w*extra)-edge(z,part,5,3,ex)[:,0].sum()))
    assert max(difference)<1.e-7
    points=np.array(points)
    errors={}
    for mode in 'emq':
        ref=kernel(quad=mode=='q',mixed=mode=='m')(points)[:,0]
        actual=one_color(mode)(points)
        assert np.isfinite(actual).all()
        np.testing.assert_array_equal(actual,ref)
        errors[mode]=float(np.max(abs(actual-ref)))
    original=load_kernel('quad')(points)[:,0]
    scaled=float(np.max(abs(actual-original)/(1+abs(original))))
    assert scaled<1.e-12,scaled
    return dict(projected_table_sizes=[len(t)for t in project()],
                angle_sector_pairs=len(difference),independent_face_maxabs=float(max(difference)),
                local_points=len(points),full_sparse_maxabs=errors,original_quad_scaled=scaled)


def check_totals():
    obj=load('v20pureH4')
    for z,p in obj['points'].items():
        assert p==assemble(float(z))
        assert abs(sum(p['selected_cells'])-sum(p['ct'])-p['H4'])<1.e-10
        assert abs(sum(map(abs,p['latest_change_by_sector']))-p['bulk_change_sumabs'])<1.e-10
        for r in p['refinements']:
            assert r['audit_sumabs']<1.e-3
        for r in p['runs']:
            assert abs(sum(r['cells'])-sum(p['ct'])-r['H4'])<1.e-10
        if z=='0.5':
            assert p['H4']==load('v20virt_psummary')['H4'][0]
        else:
            for r in p['runs']:
                n,m=r['order']
                assert r['points']==6*n**3*2*m
                assert r['audit_sumabs']<1.e-3
    return {k:p['H4']for k,p in obj['points'].items()}


if __name__=='__main__':
    item=check_local()
    print(item,flush=True)
    item['H4']=check_totals()
    (store/'v20pureH4_check.json').write_text(json.dumps(item,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(item['H4'])
