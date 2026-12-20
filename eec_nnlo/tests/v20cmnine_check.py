"""Independent z-space integrations of all seven constrained interpolants."""
import os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
from v20cmnine import read,write,path,checksum,raw_inputs,COLS,WEIGHTS,weight,np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
def check(n=128):
    source,z,v,K,G=raw_inputs()
    data=read('cmnine')
    assert data['direct_source']==checksum(path('cmjoin'))
    assert data['colors']==COLS
    V=np.array(data['profiles']['primary']);weights=np.array(WEIGHTS,dtype=float)
    assert abs(V@weights-data['weighted']['primary'])<1.e-7
    x,w=roots_legendre(n)
    x=(x+1)/2;w=w/2
    # Ordinary z panels, with a fourth-power map only on the two tails.
    panels=[(z[0]*x**4,1-z[0]*x**4,4*z[0]*x**3*w,-1)]
    for a,b in zip(z,z[1:]):
        q=a+(b-a)*x
        panels.append((q,1-q,(b-a)*w,0))
    h=(1-z[-1])*x**4
    panels.append((1-h,h,4*(1-z[-1])*x**3*w,1))
    out={}
    def poly(c,q):
        return sum(t*np.log(q)**k for k,t in enumerate(c)if t is not None)
    for j,c in enumerate(COLS):
        s=source['rows'][c]['numeric']
        p=s['p'];q=s['q'];a=s['regular_small'];b=[0]*4+s['regular_back45']
        def tmpl(x,y):return poly(a,x)*y*y+poly(b,y)*x*x
        qraw=v[:,j]-poly(p,z)/z-poly(q,1-z)/(1-z)
        f=qraw-tmpl(z,1-z)
        y=1-z;g=np.sqrt(z*y);tt=np.log(z/y)
        sp=CubicSpline(tt,g*f)
        ds=sp(tt,1)/g-(.5-z)*f
        np.testing.assert_allclose(sp(tt)/g+tmpl(z,y),qraw,rtol=1.e-12,atol=1.e-10)
        primary=data['rows'][c]['primary']
        al,be=primary['curvatures']
        sums=np.zeros(4)
        for r,t,m,k in panels:
            if k<0:
                u=r/z[0]
                if a[0]is not None:
                    H=u*(f[0]+(ds[0]/y[0]-f[0])*np.log(u)+al*np.log(u)**2)
                else:H=f[0]+(ds[0]/y[0])*(u-1)+al*(1-u)**2
            elif k>0:
                L=np.log(t/y[-1])
                H=f[-1]-ds[-1]/z[-1]*L+be*L*L
            else:H=sp(np.log(r/t))/np.sqrt(r*t)
            R=H+tmpl(r,t)
            Q=6*(t*poly(p,r)+r*poly(q,t))
            sums+=np.array([m@(t*R),m@(r*R),m@(6*r*t*R+Q),m@Q])
        delta=sums-[*s['m'],primary['C'],s['singular_C'][0]]
        assert max(abs(delta))<2.e-7,(c,delta)
        out[c]=dict(integrated=sums.tolist(),difference=delta.tolist())
        print(c,'max absolute discrepancy',max(abs(delta)))
    if source['method']['mode']=='complete'and path('cmnine_partial').exists():
        temp=read('cmnine_partial')
        assert source['method']['sha']==checksum(path('rjoin'))
        for c,b in temp['colors'].items():
            low=source['rows'][c]['numeric']['small']
            for v0,v1 in zip(b['coefficients'],low,strict=True):
                assert v0 is None or abs(v0-v1)<1.e-10
            if b['predicted']:
                pred=b['predicted']['intercept']+b['predicted']['coefficient']*low[0]
                # The archived partial response predates the independent update of the
                # last H4 grid. Transport it using its own linear node weight.
                grid=read('ninepair_pgrid')
                assert grid['z']==z[-1] and grid['base_sha256']==checksum(path('nine_pair'))
                i=grid['colors'].index(c)
                tag=data['rows'][c]['primary']
                shift=(grid['H4'][i]-grid['base_H4'][i])*tag['angular_weights'][-1]
                out[c]['grid_shift']=shift
                out[c]['shift_after_full_constant']=tag['C']-shift-b['C']
                out[c]['response_error']=tag['C']-pred-shift
                assert abs(out[c]['response_error'])<1.e-8
    primary=data['sampling']['primary']
    cov=np.asarray(primary['covariance'])
    t0=np.array([data['rows'][c]['primary']['angular_weights']for c in COLS[:3]])
    a=(weights[:3,None]*t0).ravel()
    assert abs(a@K@a-primary['weighted_three_se']**2)<1.e-7
    assert abs(weights[:3]@cov@weights[:3]-a@K@a)<1.e-7
    return dict(angles=z.tolist(),method='z-space quadrature, fourth-power endpoint panels',order=n,columns=['int (1-z)R','int zR','C','singular C'],rows=out)
if __name__=='__main__':write('cmnine_check',check())
