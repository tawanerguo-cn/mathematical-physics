from v18rv import *
geo=json.load(open(root/'results/v18rv_geom.json'))
assert len(geo)==1016
for e,M,V,n,W,k in geo:
    for i,R in enumerate((V,W)):
        assert [v for v,l,s in R if s<0]==[[0]*(2+len(set(e)))+[1]*len(M)+[0]*i]
        assert all(s for v,l,s in R)
assert sum(x[3] for x in geo)==26132 and sum(x[5] for x in geo)==32922
mp.dps=26
T,v=select('RVq','FAA')
g=prepare(T,v);b=mp.mpf('.21')
for z in ('.5',None):assert abs(g(b,z)/g(b,z,72)-1)<1e-12
for q in json.load(open(root/'results/v18rv.json'))['samples']:
    assert max(max(v['scaled'],v.get('circle',0))for v in q['rows'])<1e-10
for j,l,h,w,t in json.load(open(root/'results/v18rv_unit.json'))['samples']:
    if t is not None:assert t<1e-9
    if j>l:assert abs(unit(mp.mpf(h),j,l)/mp.mpf(w)-1)<1e-18
print('RV angular, C-weight, 1016 graphs and unit argument continuation passed')
