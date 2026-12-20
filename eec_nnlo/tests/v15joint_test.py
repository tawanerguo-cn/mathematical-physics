from v15joint_integral import *
from v15joint import predict,geom
from v14direction import walls
def cauchy(a,c,n=66):
    H=1/(1+a+c)
    U,W=rule(n)
    e0=U**4+(1-U)**4;phi0=U**4/e0
    w0=W*4*(U*(1-U))**3/e0**2
    E=[];F=[];Ln=[];G=[]
    R=34
    cut=[-R]+walls(a,c)+[R]
    for l,r in zip(cut,cut[1:]):
        for t0,w in zip(phi0,w0):
            l0=l+(r-l)*t0;t=np.exp(l0);M=min(1,t)
            d=sqrt(a);e=sqrt(c*t)
            mid=2*np.arcsin(sqrt(np.clip((M-(d-e)**2)/(4*d*e),0,1)))
            for u,v in [(0,mid),(mid,pi)]:
                if v<=u:continue
                phi=u+(v-u)*phi0
                B=(d-e)**2+4*d*e*np.sin(phi/2)**2
                D=1+t+B
                E.extend(np.log(t**2*np.minimum(M,B)**2/H/D**5))
                F.extend(2*np.log(np.maximum(1e-35,np.sin(phi))))
                G.extend(w*(r-l)*(v-u)*w0/pi)
    E,F,G=map(np.array,[E,F,G])
    from scipy.special import loggamma
    Rb=.022
    def value(b):
        # Exact radial integration in the two orientation tails on either side of [-R,R].
        norm=np.exp(loggamma(1+b)-loggamma(.5+b)+loggamma(.5))
        return (b*norm*(G@np.exp(b*(E+F)))+np.exp(b*(-4*R-log(H)-5*log(1+a)))/4+np.exp(b*(-3*R-log(H)-5*log(1+c)))/3)
    q=np.array([value(b) for b in Rb*np.exp(2j*pi*np.arange(24)/24)])
    return (np.fft.fft(q).real[:3]/24/Rb**np.arange(3))
def check():
    rows=json.loads((root/'results/v15joint.json').read_text())['rows']
    H,A=geom()[2:]
    for d in rows:
        assert np.allclose(predict(H,A,d['r'],d['t']),d['pred'],atol=1e-11)
        if d['w']==1.e-8:
            assert (d['t']<1)==('01|4' in d['flags'])
            assert (d['r']<1)==('04|1' in d['flags'])
            assert max(d['err'])<5e-4 and d['err'][-1]<1.4e-4
    for a,c in [(.36,.42),(3.,.2)]:
        H=1/(1+a+c)
        v=cauchy(a,c)+cauchy(c,a)
        y=geometry(H,a*H,c*H,50)
        print('CDR angular Cauchy',v,y,max(abs(y-v)))
        assert max(abs(y-v))<1e-6
    ds=json.loads((root/'results/v15joint_integral.json').read_text())
    assert max(r['delta'] for r in shift())<1e-30
    assert max(r['error'] for r in ds['geometry'])<2e-10
    val=np.array(ds['points']['0.5']['high'])
    assert np.max(abs(project(.5,26,38)-val)/(1+abs(val)))<1e-6
    assert max(v['leading'] for v in ds['points'].values())<1e-11
    print('soft-collinear/double-soft joint gates, radial matching, angular contour and open angles passed')
if __name__=='__main__':check()
