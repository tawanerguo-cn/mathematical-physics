"""Probe the complement map in the EERAD3 v2.0.0 four-parton exchange.
The extrapolation concerns the one-soft-quark surface, not a full NNLO result.
"""
from pathlib import Path
import ctypes as ct,os,subprocess,shlex,itertools,json,argparse
import numpy as np
from scipy.special import roots_legendre
from nsref import ROOT,OUT,transform

def load(tree):
    dest=ROOT/'build/nsref/rv.so'
    dest.parent.mkdir(parents=True,exist_ok=True)
    compiler=shlex.split(os.environ.get('FC','gfortran'))
    objs=[str(q) for q in sorted((tree/'obj').glob('*.o')) if q.name not in {'analysis.o','eerad3.o'}]
    assert any(p.endswith('/reference_eec.o') for p in objs)
    subprocess.run([*compiler,'-shared','-o',str(dest),*objs],check=True)
    lib=ct.CDLL(str(dest))
    real,integer=ct.c_double,ct.c_int
    rd,ri=ct.POINTER(real),ct.POINTER(integer)
    lib.ecuts_.argtypes=[ri,rd,ri];lib.ecuts_.restype=None
    lib.sig4zq_.argtypes=4*[ri]+[rd,rd];lib.sig4zq_.restype=real
    lib.sig3zqs_.argtypes=4*[ri]+[rd];lib.sig3zqs_.restype=real
    lib.c40_.argtypes=6*[rd];lib.c40_.restype=real
    (real*6).in_dll(lib,'qcd_')[:]=[2*np.pi,3.,4./3,4./3,2.5,3.]
    (integer*5).in_dll(lib,'intech_')[:]=[0,1,0,1,0]
    (integer*1).in_dll(lib,'plots_')[0]=0
    return lib

def event(x,d,e,t,phi):
    f=1-d-e
    A,H=d+e,e+f
    Z=e/(A*H)
    n=np.array([2*np.sqrt(t*(1-t))*np.cos(phi),2*np.sqrt(t*(1-t))*np.sin(phi),1-2*t])
    p2=np.array([0,0,1,1])*A/2
    p4=np.array([2*np.sqrt(Z*(1-Z)),0,1-2*Z,1])*H/2
    p3=np.array([0.,0.,0.,1.])-p2-p4
    mass=np.sqrt(1-x)
    def boost(p):
        v=p[:3]@n
        return np.r_[mass*p[:3]+((1-x/2-mass)*v-x/2*p[3])*n,(1-x/2)*p[3]-x/2*v]
    p=np.array([x/2*np.r_[n,1],boost(p2),boost(p3),boost(p4)])
    inv=2*(p*np.array([-1.,-1.,-1.,1.]))@p.T
    assert np.max(abs(p.sum(axis=0)-[0,0,0,1]))<1e-14
    assert np.max(abs(np.diag(inv)))<1e-14
    np.fill_diagonal(inv,0)
    return p,inv

def evaluate(lib,p,y,layer=5):
    real,integer=ct.c_double,ct.c_int
    (integer*5).in_dll(lib,'inphys_')[:]=[1,-2,layer,3,0]
    (real*16).in_dll(lib,'yij4_')[:]=y.flatten()
    (real*20).in_dll(lib,'pcut_')[:16]=p.flatten()
    (real*20).in_dll(lib,'pmom_')[:16]=p.flatten()
    var,ok=real(),integer()
    lib.ecuts_(integer(4),var,ok)
    assert ok.value==1
    labels=list(map(integer,range(1,5)))
    real4=lib.sig4zq_(*labels,real(0),var)*var.value
    sub=lib.sig3zqs_(*labels,real(0))
    a,b,c,d,e,f=y[np.triu_indices(4,1)]
    c40=lambda *v:lib.c40_(*map(real,v))
    raw=c40(a,b,c,d,e,f)
    dual=c40(f,e,d,c,b,a)
    leg=c40(f,e,c,d,b,a)
    h=-10/9+2/3*np.log(f)
    fac=float(transform()[3,4])
    v=fac*(real4-sub)
    return dict(real4=fac*real4,minus_sub=-fac*sub,total=v,weight=var.value,
                dual=2*h*dual*var.value,replace_by_leg=v+2*h*(leg-dual)*var.value,
                raw=2*h*raw*var.value,leg=2*h*leg*var.value)

def E(a,c,d,e):
    """x1^2 C40(complement), evaluated at x1=0 with t noncollinear."""
    b=1-a-c
    f=1-d-e
    A,H=d+e,e+f
    k=(f+d)*(f*a-d*c)+e*b*(d-f)
    R=2*e*f*d/(A*H)+k*(1/H-1/A)+2*b*(e*b-(f+d)*(c+a))
    return -R/(2*a*c)

def average(d,e):
    A,H=d+e,1-d
    Z=e/(A*H)
    return -2+(2*Z-1)*(A/H+H/A)-(1+e**2)/(A*H)*np.log(Z)

def slope(n):
    x,w=roots_legendre(n)
    # Endpoint flattening on each integral including d -> 1.
    x=(1+x)/2; w=w/2*np.pi*np.sin(np.pi*x)/2
    x=np.sin(np.pi*x/2)**2
    d=x[:,None];e=(1-d)*x[None,:];f=(1-d)*(1-x[None,:])
    wt=w[:,None]*w[None,:]*(1-d)
    M=average(d,e)
    h=-10/9+2/3*np.log(f)
    J=2*d*e*f/((d+e)*(e+f)*(d+f))
    return dict(n=n,unit=np.sum(wt*M),I0_without_h=np.sum(wt*M*J),
                I0_dual_log_coeff=np.sum(wt*M*J*2*h))

def audit(lib):
    """Exercise setup(), acceptcuts4, fillcommon4pee and the raw RV interfaces."""
    real,integer=ct.c_double,ct.c_int
    lib.setup_.argtypes=6*[ct.POINTER(real)];lib.setup_.restype=None
    lib.acceptcuts4_.argtypes=[ct.POINTER(real),ct.POINTER(integer)]
    lib.acceptcuts4_.restype=None
    lib.fillcommon4pee_.restype=None
    (integer*5).in_dll(lib,'inphys_')[:]=[1,-2,5,3,0]
    (real*6).in_dll(lib,'masses_')[:]=[0,0,0,0,0,1]
    (real*2).in_dll(lib,'tcuts_')[:]=[0,1e-6]
    p,y=event(.001,.24,.41,.43,.9)
    pairs=np.triu_indices(4,1)
    args=[real(q) for q in y[pairs]]
    lib.setup_(*args)
    assert np.array_equal([q.value for q in args],y[pairs])
    status=[]
    for factor in [1,.0001]:
        a,b=np.unravel_index(np.where(y>0,y,np.inf).argmin(),(4,4))
        order=[i for i in range(4) if i not in (a,b)]+[a,b]
        inv=y[np.ix_(order,order)]*factor
        inv[0,1]+=1-factor;inv[1,0]+=1-factor
        array=(real*16)(*inv.flatten()); passed=integer()
        lib.acceptcuts4_(array,passed)
        status.append(passed.value)
        if factor==1:
            data=(real*32).in_dll(lib,'invarang4_')
            data[:]=[*array,*array]
            ok=(integer*2).from_address(ct.addressof(data)+32*8)
            ok[:]=[passed.value]*2
            lib.fillcommon4pee_()
            out=(real*192).in_dll(lib,'eventinv4p_')
            allinv=np.array(out).reshape(12,4,4)
            hits=[list(map(int,np.unravel_index(np.where(q>0,q,np.inf).argmin(),(4,4)))) for q in allinv[:6]]
            assert len({tuple(h) for h in hits})==6
    assert status==[1,0]
    return dict(setup_unchanged=True,cut_flags=status,min_pairs_zero_based=hits)

def other_soft(lib):
    vals=[]
    for leg in range(4):
        for n in (3,4,5,6,7,8):
            x=10.**(-n)
            p,y=event(x,.24,.41,.43,.9)
            order=np.roll(np.arange(4),leg)
            p,y=p[order],y[np.ix_(order,order)]
            a,b,c,d,e,f=y[np.triu_indices(4,1)]
            h=-10/9+2/3*np.log(f)
            for layer,k,w in [(2,-19/2+1.5*np.log(b*e)+2/3*np.log(f)-31/9,4/3),
                              (3,19/2-1.5*np.log(a*c*d/(b*e*f)),4/27),
                              (5,-2*h,10/9)]:
                r=evaluate(lib,p,y,layer)
                v=r['total']/float(transform()[3,4])*x*x
                du=w*k*r['dual']/(4*h)*x*x
                vals.append(dict(leg=leg+1,x=x,layer=layer,L_x2=v,dual_x2=du,residual=v-du))
    return vals

def run(tree):
    lib=load(tree)
    rows=[]
    for d,e,t,phi in ((.24,.41,.43,.9),(.39,.23,.78,1.35),(.15,.55,.27,2.19)):
        for n in range(2,9):
            x=10.**(-n)
            p,y=event(x,d,e,t,phi)
            r=evaluate(lib,p,y)
            f=1-d-e
            leading=E(y[0,1]/x,y[0,3]/x,d,e)*2*(-10/9+2/3*np.log(f))*2*d*e*f/((d+e)*(e+f)*(d+f))
            out={k:x*x*v for k,v in r.items() if k!='weight'}
            print(d,n,'total',out['total'],'dual',out['dual'],'target',leading,'replaced',out['replace_by_leg'])
            rows.append(dict(d=d,e=e,t=t,phi=phi,x=x,x2_times=out,target=leading))
    ans=dict(setup_and_cuts=audit(lib),other_soft=other_soft(lib),soft_paths=rows,angular_integral=[slope(n) for n in (36,72,144,288)])
    print(ans['angular_integral'])
    (OUT/'nsref_soft.json').write_text(json.dumps(ans,indent=2)+'\n')
    return ans
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('tree',type=Path,nargs='?',default=ROOT/'build/nsref/tree')
    run(p.parse_args().tree)
