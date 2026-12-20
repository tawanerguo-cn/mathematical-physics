"""Small independent numerical and analytic checks. Full trace checks use commands in README."""
from v9angular import mp,high,angular,angular_raw,np,model,json,root,project,names
mp.dps=40
read=lambda s:json.loads((root/'results'/('v9'+s+'.json')).read_text())
assert len(read('soft'))==17 and not any(r['terms'] for r in read('soft').values())
assert set(read('mixed'))==set(names)|{'S'} and all(r['equal'] for r in read('mixed').values())
assert read('limits')['triple']['groups_checked']==93
assert read('limits')['mixed']['groups_checked']==40
for a in (2,3,4):
    r=np.array([float(k) for k in angular(mp.mpf(a))])
    assert max(abs(r-angular_raw(a,96))/(1+abs(r)))<5e-6
high()
ref=read('dipole')['points']['0.50']
h=project(mp.mpf('.5'),16,mp.mpf('.021'))
for i,c in enumerate(names):
    for k,v in enumerate(ref['total'][c]):
        assert abs(h[0][i][k]+h[1][i][k]-mp.mpf(v))/(1+abs(mp.mpf(v)))<mp.mpf('1e-14')
print('v9 soft average, mixed face certificates, high poles and finite projection passed')
from v9tc import run
from v9shape import load as split,read,T,x,y,z,a,b,c
from v9tc_check import rawmean
from fractions import Fraction as Fr
# exact Bose relabelling of each full flavour sum, including the integrated parent choice
for key,(n,d) in split().items():
    for i,j,k,l in [(y,x,c,b),(x,z,b,a)]:
        args=list(T.gens())
        args[5:7]=i,j
        if i==y:args[3:5]=k,l
        else:args[2:4]=k,l
        assert n.compose(*args)*d==n*d.compose(*args)
poles=dict(FFF_Q=2,FFA_Q=Fr(1,2),FAA_G=Fr(5,2),FFf_Q=0,FFf_G=0,FAf_G=0)
for key,pairs in json.loads((root/'results/v9ordered.json').read_text()).items():
    def val(z):
        f=read(z).subs({5:0,6:0,10:0})
        return Fr(str(f))
    c=[val(p)/val(d) for p,d in pairs]
    assert Fr(3,2)*(sum(c[1:])+c[0]/2)==poles[key]
v=run(29)
for key,row in json.loads((root/'results/v9tc.json').read_text()).items():
    assert max(abs(v[key]-row['high'])/(1+abs(v[key])))<1e-9
assert max(q[-1] for q in rawmean(6,.61,.49,44).values())<1e-8
print('v9 exact triple symmetry and leading poles, six integrated kernels and independent sphere checks passed')
