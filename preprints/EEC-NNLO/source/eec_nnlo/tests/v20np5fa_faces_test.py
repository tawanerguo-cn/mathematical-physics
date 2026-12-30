"""Checks of ordered double-angle factorization, with spin correlation retained."""
import numpy as np
from v20np5fa_real import cells,record
from v20np5fa_faces import parents,splits,spin_weights,quark
def test_spin():
    count=0;worst=0.
    for c in cells(True,False):
        if (c[10]&12)!=12 or c[7]:continue
        P=parents(c)
        Q=[i for i,p in enumerate(P)if quark(p)]
        g=next(i for i in range(3)if i not in Q)
        for r,s in ((.12,.25),(.23,.16)):
            X=np.tile([r,s,1e-25,1e-25,.28,.5,0],(6,1))
            phi=np.array([.06,.6,1.12])
            X[:,5]=.5+np.repeat(phi,2)/(np.pi if c[5]>=4 else 2*np.pi)
            X[:,6]=[0,.25]*3
            w=record(.72,c,X)
            if not c[5]:
                X[:,5]+=.25
                w=(w+record(.72,c,X))/2
            assert np.all(w[:,0]>0)
            for k in range(3):
                z=w[2*k]
                d=z[6:31].reshape(5,5)
                e=d[:,4]*np.sum(d[:,:4]**2,axis=1)
                e[list(P[2])]/=2
                p=np.array([sum(e[list(g0)])for g0 in P])
                H=p[Q[0]]*p[Q[1]]
                A=p[g]*p[Q[0]];B=p[g]*p[Q[1]]
                N3=2*H*(H+A+B)+A*A+B*B
                a,b=spin_weights(c,e)
                if not c[5]:b=0
                expect=a+b*np.cos(2*phi[k])
                have=w[2*k:2*k+2,5].mean()/N3
                err=abs(have-expect)
                count+=1
                worst=max(worst,err)
                assert err<1e-9,(c,splits(c),e,a,b,expect,have)
    print(count,worst,flush=True)
if __name__=='__main__':test_spin()
