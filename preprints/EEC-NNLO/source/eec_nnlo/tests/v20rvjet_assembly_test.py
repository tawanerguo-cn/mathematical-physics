"""The raw six-color total must reproduce both independent pentagon projections."""
from v20rvjet_complete import *
def verify():
    one=fetch('v20rvjet_audit')
    assert one['covered_count']==one['required_count']==dict(FFF=134,FFA=209,FAA=209,FFf=17,FAf=52,Fff=3)
    assert sum(one['source_count'].values())==624 and not one['missing_families']
    V=build(('v20jpent_all48',))
    for c,u in one['K3q3_epsilon'].items():
        q=A3(u)
        assert not q[-6]and not q[-5]
        assert q==convert(A3(one['A3_RV_b'][c]))==V['K3q3_epsilon'][c]
        assert q[1]==s.sympify(one['X_RV'][c])
    for key in ('FFF_plus_2FFA_plus_4FAA','FFF_minus_2FAA'):
        D=one['projections'][key]
        A=add_projection(V['A3_RV_b'],D['weights'])
        assert A3(D['K3q3_epsilon'])==A['K3q3_epsilon']
    for c in ('FFf','FAf'):
        assert A3(fetch('v20rvjet_exact_'+c)['K3q3_epsilon'])==V['K3q3_epsilon'][c]
    alt=A3(fetch('v20rvjet_d2c_alt'));D=A3(fetch('v20rvjet_d2'))
    assert D==alt and not D[-6] and not D[-5]
    assert all(not v.free_symbols and not v.has(s.log(2),s.polylog) for d in V['K3q3_epsilon'].values()for k,v in d.items())
    for tag,alt in ((1,0),(1,1),(0,1)):
        assert A3(fetch(f'v20jpent_xr{tag}_{alt}_0'))==A3(fetch(f'v20jpent_xr{tag}_{alt}_1'))
    files=fetch('v20jpent_partial')['source']
    for j in range(4):assert f'v20jpent_xr{j}_0_0'in files
    assert len(set(files))==len(files)
    assert series_add(*[(1,A3(fetch(x)))for x in files])==A3(fetch('v20jpent_last'))
    sources=('v20jpent_rpole_cut0','v20jric_rpole_cut1','v20jpent_xr0_1_0','v20jpent_xr1_1_0','v20jpent_rpole_cut3','v20rvjet_rpole')
    assert series_add(*[(1,A3(fetch(x)))for x in sources])==A3(fetch('v20jpent_rpole'))
    print('624 distinct input families, accepted pentagon totals, detector 01, two projections and all signs agree')
if __name__=='__main__':verify()

