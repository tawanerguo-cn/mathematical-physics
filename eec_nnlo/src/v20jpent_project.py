"""Color identities, including the large-Nc sum of all 48 input pentagons."""
from v20jpent_master import full0,together0
from v20jpent_assemble import base,read,combine,orders,json,s
from v20jpent_full import families
def ratios():
    for j in range(3):
        a,b,c=[together0(full0(j,k),2)for k in ('FFF','FFA','FAA')]
        assert not s.cancel(a+2*b+4*c)
        if j!=1:assert not s.cancel(a-2*c)
        else:assert s.cancel(a-2*c)
    return True
def total():
    a=read(base/'v20jpent_answer.json')
    b=read(base/'v20jpent_lower33.json')
    keys=a['families']+b['partial_families']
    assert len(keys)==len(set((c,tuple(E))for c,E,N in keys))==48
    assert {(c,tuple(E))for c,E,N in keys}==set(families())
    return {c:combine([a['A3_RV_b'][c],b['contracted_A3_RV_b'][c]])for c in ('FFF','FFA','FAA')}
def report():
    assert ratios()
    rows=total()
    def proj(a,b,c):
        return {i:s.expand(sum(w*rows[t][i]for w,t in zip((a,b,c),('FFF','FFA','FAA'))))for i in orders}
    planar=proj(1,2,4)
    data=dict(scope='Each completed projection sums all 48 original primary 013715 families. A3_RV_b before multiplying by 16.',FFF_plus_2FFA_plus_4FAA=planar)
    print('planar',planar,flush=True)
    paths=[base/name for name in ('v20jpent_rpole_cut0.json','v20jric_rpole_cut1.json','v20jpent_xr0_1_0.json','v20jpent_xr1_1_0.json','v20jpent_rpole_cut3.json','v20rvjet_rpole.json')]
    if all(t.exists()for t in paths):
        r=combine([read(t)for t in paths])
        (base/'v20jpent_rpole.json').write_text(json.dumps(r,indent=1,default=str)+'\n',encoding='utf8')
        data['FFF_minus_2FAA']=combine([proj(1,0,-2),r])
        print('FFF - 2FAA',data['FFF_minus_2FAA'],flush=True)
    (base/'v20jpent_projections.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':report()

