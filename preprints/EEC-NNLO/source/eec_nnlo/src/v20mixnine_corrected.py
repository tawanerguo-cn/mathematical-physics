"""Replace only the identical-particle exchange in archived FFA values."""
from v20cmmix import read,save,ROOT,np
from hashlib import sha256
def digest(name):
    return sha256((ROOT/'results'/(name+'.json')).read_bytes()).hexdigest()
def correct():
    out=read('v20mixnine')
    ident='v20cmex_nine';X=read(ident);tab=out['points']
    color=X['colors'].index('FFA')
    assert color==1 and X['angles']==list(map(float,tab))
    raw='v20nine_pair'
    new=read(raw)
    prim='v20np5b_table'
    alt=read(prim)
    sources=['v20mixnine',ident,raw,prim]
    out['source_sha256']={a:digest(a)for a in sources}
    out['update']='The same-flavour exchange and its covariance include the soft and triple-collinear normal rescaling once. All H5_3g, H4 and H3 terms retain their original values.'
    for key,d in tab.items():
        x=X['points'][key]
        assert abs(d['H5_exchange']-x['old'][color])<2e-8
        d['sources']['original_identity']=d['sources']['identity']
        d['sources']['identity']=ident
        d['sources']['exchange']=ident+'.json'
        d['original_exchange']=dict(value=d['H5_exchange'],se=d['scramble_se']['exchange'],FFA=d['FFA'])
        d['H5_exchange']=x['total'][color]
        d['H5']=d['H5_3g']+d['H5_exchange']
        d['FFA']=d['H3']+d['H4']+d['H5']
        se=d['scramble_se']
        se['exchange']=x['stderr'][color]
        se['combined']=float(np.hypot(se['exchange'],se['no_exchange'][-1]))
        s=d['stability']
        s['original_exchange_last_change']=s.pop('exchange_last_change')
        s['exchange_shift']=x['shift'][color]
        s['exchange_shift_last_change']=x['shift_last_change'][color]

        if key in new['points']:
            h=new['points'][key]['FFA'];ref=raw
            assert abs(d['H4']-new['h4'][key]['H4'][1])<2e-8
        else:
            h=next(v['result']for v in alt['points']if v['z']==float(key)and v['color']=='FFA')
            ref=prim
        d['H5_np5b']=dict(value=h['H5'],scramble_se=h['scramble_se'],difference=d['H5']-h['H5'],source=ref)
        print('%4s %10.3f %11.3f %9.3f %9.3f %9.3f'%(
            key,d['H5_exchange'],d['FFA'],se['combined'],s['exchange_shift'],
            (d['H5']-h['H5'])/np.hypot(se['combined'],h['scramble_se'])))
    order=out['side_covariance_H5_3g']['order']
    full=np.asarray(X['covariance'])
    idx=[3*X['angles'].index(z)+k for z in order for k in range(3)]
    E=full[np.ix_(idx,idx)]
    out['side_covariance_exchange']=dict(order=out['side_covariance_exchange']['order'],
                    source=ident,matrix=E.tolist(),warning=X['warning'])
    tot=E[1::3,1::3]+sum(np.array(v)for v in out['side_covariance_H5_3g']['parts'].values())
    np.testing.assert_allclose(np.sqrt(np.diag(tot)),[tab[str(z)]['scramble_se']['combined']for z in order],atol=1e-9,rtol=1e-10)
    out['side_covariance_H5']=dict(order=order,matrix=tot.tolist())
    out['exchange_covariance_FFA_all_angles']=dict(order=X['angles'],source=ident,matrix=full[1::3,1::3].tolist())
    return out
if __name__=='__main__':save('v20mixnine_corrected',correct())
