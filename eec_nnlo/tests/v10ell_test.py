from v10ellangle import *
from v10ell import T,a,b,c,S,Q
from scipy.special import hyp2f1
data=json.loads((root/'results/v10ell.json').read_text())
assert len(data['FFA'])==944
P=T.from_dict({tuple(p):Q(w) for p,w in data['FFA']}).subs({3:0,10:0})
s=0
for args in [(0,0,0,0),(0,1,1,0),(1,0,0,1)]:
    p=P.subs(dict(enumerate(args,6)))
    s+=p.subs({4:0,5:1})/2+p.subs({4:1,5:0})/2
    if any(args):s+=p.subs({4:1,5:1})
assert s==-3*a*b*c*(a+b+c)/4
outer,radii,ang,ra,C=basis()
assert len(ra)==97
for d in [.1,.061+.02j]:
    g=harmonics(d,21,np.array([1.]))
    for k,v in g.items():
        i,j,p,q=k
        if (i+q,j+p,0,0) in g:
            assert max(abs(v-g[i+q,j+p,0,0]))<1e-12
tab=json.loads((root/'results/v10ellangle.json').read_text())['rows']
assert len(tab)==9
for key,x in tab.items():
    z=float(key)
    exact=-z*hyp2f1(3,3,6,z)/(160*(1-z))
    assert abs(x['high'][0])<1e-7
    assert abs(x['high'][1]-exact)/(1+abs(exact))<1e-8
    assert x['scaled_change']<1e-6
y=run(.5,17,24,42,20,.08)
assert np.max(abs(y-tab['0.5']['high'])/(1+abs(y)))<1.e-6
check=json.loads((root/'results/v10ellcheck.json').read_text())
for item in check.values():
    assert abs(item['scaled_deviation'])<4
    assert abs(item['compiled'][0]/item['compiled'][1]-1)<.001
print('Full RRg crossed numerator, longitudinal harmonic limit, analytic fourth pole and finite angle passed')
