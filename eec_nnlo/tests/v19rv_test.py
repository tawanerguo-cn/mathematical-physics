from v19rv_check import *
table=table2()
assert len(table)==9095 and len(set((k,m,a,r)for c,k,m,a,r,d,v in table))==849
loadj=lambda name:json.loads((root/'results'/('v19rv_'+name+'.json')).read_text())
x=loadj('exact')
assert len(x['scaled'])==16 and max(map(float,x['scaled'].values()))<1e-15
x=loadj('answer')
assert len(x['values'])==10 and float(x['scaled'])<1.e-13
for h in (2.61,2.86):
    f=evaluator(C(str(h)),99)
    ref=float(f((1,1,1),0,(0,1,1,1),(1,1,1)).real.mid())
    assert abs(quad(h,42)/ref-1)<3.e-8
print('v19 RV disconnected 849 integrals and independent numerical box quadrature passed')
