"""Certified partial and complete color assembly for the full 013715 block."""
from v20jpent_project import *
from v20jpent_last import last
from v20jpent_kummer import angular

def zerocut():
    L=last(0,1)
    for pw,nu,eta,A,h,v in L:
        p,q,f,x,y,r,v,w,d,g=pw
        assert f>=1 and g==1
        assert not angular(0,1,(f-A,p,q))[0]
    return len(L)
def collectlast():
    assert zerocut()==245
    files=[*(f'v20rvjet_pc{i}_{j}'for i in [0,2]for j in [0,1]),
            *(f'v20jpent_xr{z}_0_0'for z in range(4)),
            *(f'v20jreik_last{j}'for j in range(3)),
            'v20rvjet_last']
    raw={fn:read(base/(fn+'.json'))for fn in files}
    cutfiles=['v20jric_last_det0','v20jric_last_det1','v20rvjet_d2']
    for fn in cutfiles:
        if (base/(fn+'.json')).exists():raw[fn]=read(base/(fn+'.json'))
    missing=[j for j,k in enumerate(cutfiles)if k not in raw]
    a=combine(list(raw.values()))
    v=read(base/'v20jpent_rpole.json')
    b=combine([v]);r0=total()
    t={}
    for color,x,y in [('FFF',2,1),('FFA',-3,-s.S.Half),('FAA',1,0)]:
        t[color]={k:s.expand(r0[color][k]+x*a[k]+y*b[k])for k in orders}
    keys=[[c,E,[0,1,3,7,15]]for c,E in families()]
    pp=read(base/'v20jpent_projections.json')
    assert all(not s.expand(t['FFF'][k]+2*t['FFA'][k]+4*t['FAA'][k]-s.sympify(pp['FFF_plus_2FFA_plus_4FAA'][str(k)]))for k in orders)
    assert all(not s.expand(t['FFF'][k]-2*t['FAA'][k]-s.sympify(pp['FFF_minus_2FAA'][str(k)]))for k in orders)
    partial=dict(source=list(raw),cut0det1_zero_rows=245,missing_cut1_det=missing,
        add_each_missing_to_A3_RV_b={'FFF':2,'FFA':-3,'FAA':1},current_FAA_remainder=a,partial_total_A3_RV_b=t)
    (base/'v20jpent_partial.json').write_text(json.dumps(partial,indent=1,default=str)+'\n',encoding='utf8')
    print('missing',missing,'partial FAA',a,flush=True)
    if missing:return
    (base/'v20jpent_last.json').write_text(json.dumps(a,indent=1,default=str)+'\n',encoding='utf8')
    assert all(not t[c][k]for c in t for k in (-6,-5))
    assert all(not x.free_symbols for row in t.values() for x in row.values())
    data=dict(status='All 48 families assembled. Both color identities and cancellation of the two highest poles checked.',scope='All 48 N=013715 primary families, b=-epsilon before multiplying by 16.',families=keys,A3_RV_b=t)
    (base/'v20jpent_all48.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':collectlast()

