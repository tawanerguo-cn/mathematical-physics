"""Independent moments, single angles and two-azimuth support crosschecks."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
import v20ninepure_support as r
from v20ninepure import grid,np,put
from math import pi
def moments():
    out=[]
    for g in (1,2):
        for c in (1.,.1,.03):
            w=r.rule(52,g,1.e-24,-1,c)
            checks=[]
            for power in range(4):
                val=(w[:,0]**power)@w[:,1:]
                ref=np.r_[0.,(-g/power)**np.arange(4)/power] if power else np.array([1/g,0,0,0,0])
                checks.append(float(max(abs(val-ref))))
            out.append(dict(g=g,c=c,errors=checks))
    return out
def circular():
    # At fixed radii compare an independent midpoint rule, without any
    # test on angular support, against the analytic interval prescription.
    points=((.01,0,.019,.25,.021,.75),(.99,2,.041,.3,.019,.41),
            (.95,4,.11,.2,.15,.61),(.99,5,.08,.2,.3,.17),
            (.1,10,.77,.43,.62,.24),(.9,11,.99,.77,.2,.16),
            (.1,12,.7,.32,.49,.71),(.99,15,.81,.26,.45,.51))
    out=[]
    split=np.array([[.46,0.,1.,0.,0.,0.,0.]])
    for z,i,*q in points:
        radius=[np.array([[u,1.,0.,0.,0.,0.]])for u in q]
        for single in (0,1,2):
            if single:
                n=4093
                phi=np.pi*(np.arange(n)+.5)/n
                a=np.zeros(n)
                u,v=(phi,a)if single==1 else (a,phi)
                base=np.column_stack([np.cos(u),np.sin(u),np.cos(v),np.sin(v),np.ones(n)/n])
            else:
                n=251
                base=grid.ang(n)
            ref=grid.block(z,i,radius,base,split,fast=False)
            y=r.cell(z,i,radius,r.angles(151),split,single,2)
            diff=float(max(abs(y-ref))/(1+max(abs(ref))))
            out.append(dict(z=z,chart=i,single=single,ref=float(ref[0]),value=float(y[0]),scaled=diff))
    return out
def main():
    a=moments()
    b=circular()
    print('moments',a)
    print('angles',*[row for row in b if row['scaled']>1.e-7],sep='\n')
    assert max(max(d['errors'])for d in a)<1.e-6
    assert max(d['scaled']for d in b if d['single'])<1.e-4
    assert max(d['scaled']for d in b)<.005
    assert sum(d['ref']!=0 for d in b)>=10
    put('v20ninepure_support_check.json',dict(moments=a,angles=b))
if __name__=='__main__':main()
