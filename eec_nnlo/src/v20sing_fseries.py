"""Unregulated four-quark F using analytic moments on the measured-recoil sectors.
Physical axes (12,13) include the two and four detector multiplicities."""
from v20sing_fkernel import *
from v20sing_mix_series import rule,smooth
from time import perf_counter
from scipy.special import hyp2f1
from math import prod
from fractions import Fraction
import json
def nodes(n,kind,shape):
    if isinstance(n,int):n=(n,)*4
    ab=[]
    for i,m in enumerate(n):
        x,w=rule(m,kind)
        s,ds=smooth(x,shape[i])
        ab.append((s,ds*w))
    for i in range(0,n[0],max(1,8192//prod(n[1:]))):
        aa=[tuple(v[i:i+max(1,8192//prod(n[1:]))]for v in ab[0])]+ab[1:]
        a,w,u,v=[b.ravel()for b in np.meshgrid(*(p[0]for p in aa),indexing='ij')]
        W=prod(np.meshgrid(*(p[1]for p in aa),indexing='ij')).ravel()
        yield a,w,u,v,W
def angular(a,z,u,v,split=0):
    l=np.sqrt(z/(1-z))*a
    d=np.sqrt(1+l*l)
    for s,T in ((1,l/(d+1)),(-1,1/(d+l))):
        if split==1:
            yield T*s*u,u*v,T*u
            yield T*s*u*v,u,T*u
            continue
        yield T*s*u,T*u*v,T*T*u
        yield T*s*u*v,T*u,T*T*u
        yield T*s*v,T+(1-T)*u,T*(1-T)

def evaluate(z,n=8,kind='fejer',shape=(4,1,4,1),precision='double',split=0,report=False):
    st=perf_counter();z=float(Fraction(str(z)))
    if not 0<z<1:raise ValueError('open angle')
    rows=[];worst=0.;peak=0.;count=0
    for a,w,u,v,W in nodes(n,kind,shape):
        d=np.sqrt(1-z+z*a*a)
        factor=(1-w+d*w)*(d*(1-w)+w)
        base=W*a*((1-a)*(1+a))**5*(w*(1-w))**2/factor**3*(8/np.pi)
        tab=[]
        for t,k,j in angular(a,z,u,v,split):
            wt=base*(1-k*k)*j/((1+t*t)*(1+k*k)**2)
            q=values(z,a,w,t,k,precision)
            if not np.isfinite(q).all():raise ArithmeticError('nonfinite F chart')
            count+=len(a)
            weighted=wt[:,None]*q
            peak=max(peak,np.max(abs(weighted[:,:2])))
            worst=max(worst,np.max(weighted[:,4]))
            tab.append([*np.sum(weighted,axis=0),np.sum(wt)])
        rows.append(tab)
    sect=np.sum(rows,axis=0)
    S=sect.sum(0)
    phase=hyp2f1(3,3,7,z)/360
    out=dict(z=z,n=n,kind=kind,shape=list(shape),split=split,precision=precision,
             same=S[0],cross=S[1],total=S[0]+S[1],phase=S[-1],phase_error=S[-1]-phase,
             max_weight=peak,largest_primitive=worst,calls=count,seconds=perf_counter()-st,
             sectors=sect.tolist())
    if report:print(n,kind,shape,split,'%.12g %.12g %.14g  %.3g  %.3g %.2f'%
                    (S[0],S[1],S[0]+S[1],out['phase_error'],peak,out['seconds']),flush=True)
    return out
def level_orders(level):
    if not isinstance(level,int)or level<1:raise ValueError('positive integer F level')
    m=4+4*level
    return (m,m,2*((3*m+7)//8),2*((5*m+15)//16))
def record(z):
    a=Fraction(str(z))
    out=dict(z=str(a),scope='F_q ordered projection, both orbits included, Born dz, kappa stripped',steps=[])
    target=ROOT/'results'/('v20sing_fseries_'+str(a).replace('/','_')+'.json')
    for level,kind in [(1,'fejer'),(2,'fejer'),(3,'fejer'),(3,'legendre')]:
        ans=evaluate(a,level_orders(level),kind,report=True)
        ans['level']=level
        out['steps'].append(ans)
        target.write_text(json.dumps(out,indent=1,allow_nan=False)+chr(10),encoding='utf-8')
    return out
if __name__=='__main__':
    for z in sys.argv[1:]:record(z)
