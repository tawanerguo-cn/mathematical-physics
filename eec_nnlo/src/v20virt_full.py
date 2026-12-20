"""Local shared library and test for the full six-colour kernel."""
from v20virt_fgrid import *
def library(quad):
    import os,shutil
    tag='quad'if quad else 'extended'
    dst=work/('full_'+tag+'.dll')
    cpp=root/'src/v20virt_full.cpp'
    if not dst.exists()or max(cpp.stat().st_mtime,(root/'src/v20virt.cpp').stat().st_mtime)>dst.stat().st_mtime:
        from v20virt_build import build
        if not (work/'kernels.hpp').exists():build(quad)
        obs=sorted(work.glob(tag+'*.o'))
        if len(obs)!=26:
            build(quad,link=False)
            obs=sorted(work.glob(tag+'*.o'))
        assert len(obs)==26
        subprocess.run(['g++','-std=gnu++17','-march=x86-64','-O3','-fno-math-errno','-I.','-I../../src',str(cpp),*(o.name for o in obs),'-lgfortran','-lquadmath','-shared','-o',dst.name]+(['-DQUAD']if quad else []),cwd=work,check=True)
    with os.add_dll_directory(str(Path(shutil.which('g++')).parent)):
        f=ctypes.CDLL(str(dst)).full
    f.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];f.restype=None
    def call(s):
        s=np.ascontiguousarray(s,dtype='d')
        out=np.empty_like(s)
        f(s.size//6,s.ctypes.data,out.ctypes.data)
        return out
    return call
def full_box(z,part,x,y,r,az):
    L=np.log(x);M=np.log(y)
    def geom(mode):return angular_data(z,part,x,y,r,az,mode)
    ev,u=geom('hard')
    px=part<5;py=part<2 or part>=4
    X=Y=O=Ex=Ey=Eo=0
    if px:
        s,a=geom('soft')
        q=s[...,None]/4
        t=a(0);p=a(1);d=a(-1)
        X=t+(p-d)/2*L[...,None]+((p+d)/2-t)*L[...,None]**2
        Ex=q*(t-q*(p-d)/4+q*q*((p+d)/2-t)/3)
    if py:
        s,a=geom('col')
        q=s[...,None]/2
        t=a(0);p=a(1)
        Y=t+(p-t)*M[...,None]
        Ey=q*(t-q*(p-t)/2)
    if px and py:
        s,a=geom('corner')
        t=a(0,0);p=a(1,0);q=a(-1,0);w1=a(0,1)
        r0=(p-q)/2;r1=w1-t;r2=(p+q)/2-t;r3=a(1,1)-p-w1+t
        O=t+r0*L[...,None]+r1*M[...,None]+r2*L[...,None]**2+r3*(L*M)[...,None]
        l=s[...,None]
        Eo=(l*l/8)*(t/2-l/6*(r0/4+r1/2)+l*l/24*(r2/8+r3/8))
        U=(s+2*M)[...,None]/4
        Ex=Ex-U*(t+M[...,None]*r1-U*(r0+M[...,None]*r3)/2+U*U*r2/3)
        U=(s+4*L)[...,None]/2
        Ey=Ey-U*(t+L[...,None]*r0+L[...,None]**2*r2-U*(r1+L[...,None]*r3)/2)
    return ev,u,-X-Y+O+Ex*x[...,None]+Ey*y[...,None]+Eo*(x*y)[...,None]
if __name__=='__main__':
    s=np.array([[.1,.2,.15,.25,.12,.18]]*20)
    for q in (False,True):
        f=library(q)
        tic=time.perf_counter();v=f(s)
        print('quad',q,v[0],(time.perf_counter()-tic)/len(v),flush=True)
