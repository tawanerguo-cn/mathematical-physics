"""FAf four-parton contribution. Same subtraction as v20virt_grid."""
from v20virt_grid import *
import ctypes
def build(quad=False):
    from v20virt_build import source
    from v9cone_b import code as generate
    from v11weight import delta
    work.mkdir(exist_ok=True,parents=True)
    if not (work/'kernels.hpp').is_file():(work/'kernels.hpp').write_text(generate(3)+delta(),encoding='utf8')
    src=source(quad)
    src=src[:src.index('      subroutine vrloop')]+src[src.index('      real(8) function C40'):src.index('      function fLA34')]+src[src.index('      function LNF'):src.index('      function ua14')]
    if not quad:
        import re
        src=re.sub(r'      function li2\(x\).*?\n      end\n',"""
      function li2(x)
      implicit real*8(a-z)
      y=min(x,1d0-x)
      t=-log(1d0-y)
      if(y.lt.1d-6)t=y*(1d0+y*(.5d0+y*(1d0/3d0+y*.25d0)))
      h=t*t
      v=t*(1d0-t/4+h*(1d0/36+h*(-1d0/3600+h*(1d0/211680
     .+h*(-1d0/10886400+h*(1d0/526901760
     .+h*(-691d0/16999766784000d0+h*(1d0/1120863744000d0
     .+h*(-3617d0/181400588328960000d0
     .+h*(43867d0/97072790126247936000d0))))))))))
      if(x.gt.0.5d0)then
         v=acos(-1d0)**2/6d0-v
         if(x.lt.1d0)v=v-log(x)*log(1d0-x)
      endif
      li2=v
      end
""",src,flags=re.S)
    src+="""
      subroutine afset(s)
      implicit real*8(a-z)
      dimension s(6)
      call setup(s(1),s(2),s(3),s(4),s(5),s(6))
      end
      subroutine afget(i,j,k,m,s,t)
      implicit real*8(a-z)
      integer i,j,k,m
      dimension s(6),t(4)
      t(1)=C40(s(1),s(2),s(3),s(4),s(5),s(6))
     .+C40(s(1),s(5),s(4),s(3),s(2),s(6))
      t(2)=LNF(i,j,k,m)
      t(3)=2*(ua12(i,j,k,m)+ua12(j,i,k,m))
     .+ub12(i,j,k,m)+ub12(j,i,k,m)
      t(4)=uc12(i,j,k,m)+uc12(j,i,k,m)
      end
"""
    tag='af2'+('quad'if quad else 'ext')
    flag='16' if quad else '10'
    p=work/(tag+'.f')
    dst=work/(tag+'.dll')
    cpp=root/'src/v20virt_faf.cpp'
    if not dst.exists()or dst.stat().st_mtime<cpp.stat().st_mtime or not p.exists()or src!=p.read_text(encoding='utf8'):
        p.write_text(src,encoding='utf8')
        subprocess.run(['gfortran','-ffixed-line-length-72','-O2','-march=x86-64','-fno-math-errno','-w','-freal-4-real-'+flag,'-freal-8-real-'+flag,'-c',p.name,'-o',tag+'.o'],cwd=work,check=True)
        subprocess.run(['g++','-std=gnu++17','-O3','-march=x86-64','-fno-math-errno','-I.','-I../../src',str(cpp),tag+'.o','-lgfortran','-lquadmath','-shared','-o',dst.name]+(['-DQUAD']if quad else []),cwd=work,check=True)
    return dst
@lru_cache(None)
def engine(quad=False):
    import os,shutil
    with os.add_dll_directory(str(Path(shutil.which('g++')).parent)):
        f=ctypes.CDLL(str(build(quad))).faf
    f.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];f.restype=None
    def call(s):
        s=np.ascontiguousarray(s,dtype='d')
        out=np.empty_like(s)
        f(s.size//6,s.ctypes.data,out.ctypes.data)
        return out
    return call
def compare():
    v=quadrature(6)[0]
    a=np.pi*(np.arange(4)+.5)/4
    X,Y,R,A=np.meshgrid(v[::2],v[::2],v[::2],a,indexing='ij')
    for quad in (False,True):
        f=engine(quad)
        for p in (0,1,4,5):
            S,W=angular_data(.5,p,X,Y,R,A,'hard')
            tic=time.perf_counter()
            out=f(S)
            print('cost',quad,p,1e6*(time.perf_counter()-tic)/X.size,flush=True)
            ref=run(S[:1,:1],quad=True)[...,3:]
            print('error',np.max(np.abs((ref-out[:1,:1,...,3:])/(1+abs(ref))),axis=(0,1,2,3)),flush=True)
if __name__=='__main__':compare()
