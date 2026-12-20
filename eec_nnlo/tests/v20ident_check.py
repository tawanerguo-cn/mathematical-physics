"""Independent 4D current, phase limits, recoil transfers and angular moments."""
from pathlib import Path
import json,sys
import numpy as np
from mpmath import mp
from cdri5_current import ordered
from exch_kernel import c40_lit
from v20ident_build import test
from v20ident import local,partial,halton,DEFAULT
from v20ident_transfer import moments,hard,hard_series,matching,residue,angular,omit
import nlo
root=Path(__file__).resolve().parents[1]

def direct_angle(z,m,t,u):
    # Integrate the alternate invariant form of C40 on the unprojected ring.
    # The 24 entry uses the same integrated antiquark exchange substitution.
    phi=(np.arange(2048)+.5)*np.pi/2048
    x=(1-m)*t;y=(1-m)*(1-t)/(1-z*x)
    g=z*x*y;A=x-g;B=y-g;r=A*u;p=A*(1-u)
    Z=z*m/(1-z*(1-m))
    Y=B*((1-Z)*u+Z*(1-u)+2*np.sqrt(Z*(1-Z)*u*(1-u))*np.cos(phi))
    K=B-Y
    out=np.zeros((len(phi),4))
    for i,(weight,inv) in enumerate([(2,(g,Y,K,r,p,m)),(1,(K,g,Y,p,m,r)),
            (2,(K,p,m,g,Y,r)),(1,(K,m,p,Y,g,r))]):
        a,b,c,d,h,f=inv
        v=weight*c40_lit(*inv)
        if i==3:a,d=p,r
        out[:,0]+=v
        out[:,1]+=v*np.log(d*f)
        out[:,2]+=v*np.log(a*b*c*d*h*f)
        out[:,3]+=v*np.log(b*h)
    return out.mean(axis=0)

def rel(a,b):
    return float(np.max(abs(a-b))/(1+np.max(abs(b))))

def current():
    x=np.random.default_rng(1259).uniform(.1,.9,(4,8))
    a=test(x,.5,True,DEFAULT)
    errors=[]
    for row in a:
        p=row[19:39].reshape(5,4)
        assert abs(row[:10].sum()-1)<1e-14
        assert np.max(abs(p.sum(axis=0)-np.array([1,0,0,0])))<1e-13
        k,l=ordered(p,4,None)
        errors.append(rel(row[10:12],np.array([-k/2,(l-k)/8])))
    return errors

def limits(z,mode):
    v=np.array([.57,.62,.41,.62,.43,.73,.38,.24])
    out={}
    for eps in [2e-3,2e-4,2e-5]:
        inputs=np.tile(v,(6,1))
        inputs[0,0]=1-eps;inputs[1,1]=eps
        inputs[2:,6]=(np.arange(4)+eps)/4
        y=test(inputs,z,True,mode)
        out[str(eps)]=[rel(a[15:17]+a[17:19],a[13:15])for a in y]
    return out

def transverse():
    # At identity optical flow, the compressed S3 kernel equals the
    # invariant expression at finite recoil, not just at small w.
    x=np.random.default_rng(159).uniform(.1,.9,(8,8))
    a=test(x,-1,True,8)
    err=[]
    for row in a:
        A,B,C,U,d,h,j,f,k,l=row[:10]
        H=A+B+C+d+h+f
        t=A+B+C
        x,y,z=A/t,B/t,C/t
        p=x+y;q=y+z;v=d+h+f
        K=(x*f-z*d)*(x+z)+y*h*(z-x)
        P=-(2*y*x*z/(p*q)+K*(z-x)/(p*q*v)+2*h*(y*h-(x+z)*(d+f))/(v*v))/(d*f)
        a1=H*U/t;a2=1-H-a1
        T=(2*H+a1*a1+a2*a2)/(a1*a2)
        Cweight=0
        for i,j,k in [(H,a1,a2),(a1,H,a2),(a2,H,a1)]:
            Cweight+=3*i*(1-i/((i+j)*(i+k)))
        err.append(rel(row[17],P*T*Cweight))
    return max(err)

def integrate_residue(n=112):
    # Independent integration after averaging over the relative azimuth.
    # W(d,0) has a zero at d=y/u. Split the cosine integral there.
    a,w=np.polynomial.legendre.leggauss(n)
    v=(1+a)/2
    b=v**3/(v**3+(1-v)**3)
    J=3*w*b*(1-b)/(2*v*(1-v))
    p,q=np.meshgrid(b,b)
    t=(1-q)/(1-p*q);u=(1-p)/(1-p*q)
    y=u*(1-q);x=p*t;z=q*u
    jac=np.outer(J,J)*t*u/(1-p*q)
    r=1-p*q
    def term(A,sign):
        d=t*A
        # W(d,0)/(u*(A-r)) evaluated after exact division.
        one=(1+y*y-2*d*t)/u
        c=2+2*y-(x*(x+z)-y*(z-x))*(z-x)/(t*u)
        rest=c-4*d-2*u*((1-r)*A+r*(1-A))
        return (sign*one+rest)/(t*A)
    # The part below r is constant. Above r isolate its known 1/A term.
    c=2*(1+y*y)/(t*u)
    density=r*term(r/2,-1)+(1-r)*(term((1+r)/2,1)-2*c/(1+r))-c*np.log(r)
    return float(np.sum(jac*density)/2)

def transfers():
    z=.5
    exact=float(-2*nlo.identical(z))
    log=-2*float(list(json.loads((root/'results/exch.json').read_text())['runs'].values())[-1]['0.5']['log_integral'])
    out=[]
    for n in [10,16,22]:
        four=moments(z,n,4)
        three=hard(z,n,4)
        E4,E3=matching(four,three)
        out.append(dict(n=n,four=four.tolist(),three=three.tolist(),E4=E4.tolist(),E3=E3.tolist(),
                        plain_error=four[0]-exact,log_df_error=four[1]-log))
    return out

def volume(z):
    a,w=np.polynomial.legendre.leggauss(24)
    t,w=(1+a)/2,w/2
    m=t[:,None]
    x=(1-m)*t;y=(1-m)*(1-t)/(1-z*x)
    M=np.outer(w,w)*(1-m)*(x*y)**2/(2*(1-z*x))
    x=t;y=(1-t)/(1-z*x)
    A=w*(x*y)**2/(2*(1-z*x))
    return np.array([5*np.sum(m*M),18*M.sum(),A.sum()/4])

def geometry():
    from scipy.stats import qmc
    from v20ident_build import evaluate
    x=qmc.Sobol(8,scramble=True,seed=527).random_base2(14)
    out={}
    for z in [.25,.5,.75]:
        h=evaluate(x,z,False,648)[:,::2]
        out[str(z)]=(h.mean(0)/volume(z)).tolist()
    return out

def main():
    mp.dps=30
    record={}
    record['current_errors']=current()
    record['azimuth_errors']=[rel(angular(*p),direct_angle(*p))for p in [
        (.5,.36,.52,.64),(.35,.29,.6,.04),(.82,.4,.2,.52),(.22,.35,.71,.97)]]
    record['screen_identity_error']=transverse()
    record['residue']=[float(residue()),integrate_residue()]
    record['limits']={str((z,m)):limits(z,m) for z,m in [(.5,DEFAULT),(.25,DEFAULT),(.75,DEFAULT),(.5,0)]}
    record['transfer']=transfers()
    record['hard_series_errors']=[rel(hard_series(z,180),hard(z,28))for z in [.25,.5,.75]]
    record['geometry_ratios']=geometry()
    record['partial_check']=partial(.5,9).tolist()
    x=halton(1,257)
    record['precision_rel']=rel(local(x),local(x,wide=True))
    print(json.dumps(record,indent=2))
    assert max(record['hard_series_errors'])<1e-12
    assert np.max(abs(np.array(list(record['geometry_ratios'].values()))-1))<.035
    assert max(record['current_errors'])<1e-9
    assert max(record['azimuth_errors'])<2e-11
    assert record['screen_identity_error']<1e-10
    assert abs(np.diff(record['residue'])[0])<2e-7
    for v in record['limits'].values():
        first,mid,last=np.array(list(v.values()))
        assert np.max(last)<.01 and np.max(last)<.025*np.max(first)
    assert abs(record['transfer'][-1]['plain_error'])<2e-6
    assert abs(record['transfer'][-1]['log_df_error'])<5e-5
    assert record['precision_rel']<1e-6
    if '--save'in sys.argv:
        (root/'results/v20ident_check.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')

if __name__=='__main__':main()

