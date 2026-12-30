from v11inclusive import main
from v11fff import full,pts,np,root,json
assert main()==json.loads((root/'results/v11inclusive.json').read_text())
assert max(json.loads((root/'results/v11local.json').read_text()).values())<1.e-11
x=pts('v11residual');p=pts('v11power');z=pts('v11fff');a=pts('v11assemble')
assert len(x)==9 and x.keys()==p.keys()==z.keys()==a.keys()
for j,v in x.items():
    assert v['21']['high']<1.2e-4 and v['21']['casimir_error']<.0012
    assert p[j]['scale']<1.5e-5
    assert z[j]['scaled']<2.e-11
    np.testing.assert_allclose(z[j]['RR'],a[j]['integrated_RR'][:4],atol=1e-8)
    assert max(abs(np.array(a[j]['mesh_error_proxy'])))/(1+z[j]['RR'][0])<.0005
for tag,row in full(.5).items():np.testing.assert_allclose(row,z[.5][tag],rtol=1.e-10,atol=2.e-10)
print('v11 weighted cuts, inclusive test, power variation, FFF recoil and all four poles passed')
from v11identity import check
assert check()==json.loads((root/'results/v11identity.json').read_text())
print('FFF cancellation at arbitrary three-body invariants passed')
