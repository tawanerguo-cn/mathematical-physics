from v8six_join import *
from v8six_fixed import fixed
from v8six_dual import schwinger
import mpmath as mp
def check():
    prev=json.load(open(ROOT/'results/v7ward.json'))
    for ij in old.residual()[:6]:
        y=fixed(ij,*prev['params'],24)
        ref=prev['old_trace'][-1]['%s_%s'%ij]
        assert abs(y/ref-1)<3e-10
    # Independently evaluate the two-positive connection at finite epsilon.
    for e in map(mp.mpf,['-.123','.081']):
        for l in map(mp.mpf,['.007','.71']):
            lhs=mp.hyp2f1(1,1,1-e,1-l)/e**2
            rhs=mp.pi/mp.sin(mp.pi*e)/e*((1-l)/l)**e/l+mp.hyp2f1(1,1,2+e,l)/e/(1+e)
            assert abs(lhs/rhs-1)<mp.mpf('1e-50')
    # Build the four-dimensional projective sectors. At most four poles can occur.
    for ij in old.residual()[:6]:
        assert max(int(x.split()[5])for x in schwinger(ij,6,proj=True)[0])<=4
    # At leading order only the two-negative group of (2,3) can carry three poles.
    cand=[]
    ij=(2,3)
    for ax,T in decomp(ij).items():
        p=max(next(i for i,t in enumerate(d)if t)-next(i for i,t in enumerate(n)if t)for _,n,d in T)
        for M in fan(ax):
            b,d=chart(ij,ax,M,T)
            depth=int(sum(b<=0))+p
            assert depth<=3
            if depth==3:
                assert ax==(2,3) and p==0 and sorted(d[b<=0])==[2,3,4]
                cand.append(M)
    assert len(cand)==4
    T=decomp(ij)[(2,3)]
    R={tuple(k):n[0]//d[0] for k,n,d in T if n[0] and k[3]==-1}
    assert R=={(-1,-1,3,-1,1,0,0,0):-4,(-1,0,2,-1,1,0,0,0):-4,(0,-1,2,-1,1,0,0,0):-4}
    half=join()
    assert np.allclose(half['combined118'],read('join')['combined118'],rtol=1e-12,atol=1e-12)
    assert abs(half['combined118'][0])<1e-6 and abs(half['combined118'][-1]-11)<.1
    for x in read('2_3')['runs']:
        if x['N']<20 or x['power']!=1 or x['z']!='0.5':continue
        z=mp.mpf(x['z'])
        assert abs(x['values'][0]-z*mp.hyp2f1(3,3,6,z)/(360*(1-z)))<mp.mpf('1e-10')
    print('v8six angular cones, positive-parameter connection, sector depths, leading pole and bare half-angle sum OK')
if __name__=='__main__':check()
