"""Extract only the pinned EERAD3 primitive functions and maps for RR layer D."""
import sys,shutil,hashlib,subprocess,re
from pathlib import Path
root=Path(__file__).resolve().parents[1]
work=root/'build/v5d5'
work.mkdir(parents=True,exist_ok=True)
refs=root/'refs/reference'
src=work/'tree/src'
if 'cpp' not in sys.argv:
    arc=refs/'eerad.tar.gz'
    assert hashlib.sha256(arc.read_bytes()).hexdigest()=='1c813ee2e80145b17afc65d1db1eec0e0346d3f31f81dd630f0218b4d82f60fb'
    src.parent.mkdir(exist_ok=True)
    subprocess.run(['tar','xzf',arc,'--strip-components=1','-C',src.parent],check=True)
def functions(file,names):
    x=(src/file).read_text()
    for name in names.split():
        match=re.search(r'(?im)^      (?:real\(8\) )?(?:subroutine|function) '+name+r'\(.*?^      end\s*$',x,re.S)
        assert match,name
        yield match[0]+'\n'
def build():
    tree=['Zqq/treeZQ.f','A14352 A15432']
    ant=['core/ants.f','A30y5map sa30y5map sd30y5map E30y5map Q30y5map A30y5 G30y5 A40 B40 B40i E40G E40i']
    geom=['core/kinematics.f','DAK DAK2 pmap5to4 pmap5to3 pmap5to4to3C pmap5to4to3D']
    single=['Zqq/aversub0ZQ.f','A14352s A15432s']
    double=['Zqq/aversub1ZQ.f','B50ads']
    code=''
    for part in tree,ant,geom,single,double:code+=''.join(functions(*part))
    # Swap daughter 1 and 3 to keep the primary quark label on the quark.
    old='call pmap5to3(i5,i3,i4,i1,i2,1,3,2)'
    assert code.count(old)==1
    code=code.replace(old,'call pmap5to3(i5,i3,i4,i1,i2,3,1,2)')
    code+=r'''
      subroutine real5(s,q,red,which)
      implicit real*8(a-h,o-z)
      real*8 s(5,5),q(4,5),red(2)
      common/yij5/y(5,5)
      common/pmom/p(4,5)
      common/plots/plot
      logical plot
      integer which
      plot=.true.
      y=s
      p=q
      red(1)=A15432(y(1,2),y(1,3),y(1,4),y(1,5),y(2,3),
     +      y(2,4),y(2,5),y(3,4),y(3,5),y(4,5))
      red(2)=A14352(y(1,2),y(1,3),y(1,4),y(1,5),y(2,3),
     +      y(2,4),y(2,5),y(3,4),y(3,5),y(4,5))
      if(which.eq.0)return
      a=A15432s(1,2,3,4,5,-1d0)
      b=A14352s(1,2,3,4,5,-1d0)
      c=B50ads(1,2,3,4,5,-2d0)
      return
      end

      subroutine ecuts(n,v,ip)
      implicit real*8(a-h,o-z)
      common/pcut/ppar(4,5)
      call storemom(n,ppar)
      v=1d0
      ip=1
      return
      end

      subroutine bino(n,w,k)
      implicit real*8(a-h,o-z)
      call storewt(w)
      return
      end

      subroutine distrib(w)
      implicit real*8(a-h,o-z)
      stop 'unexpected distrib'
      end
'''
    (work/'kernel.f').write_text(code)
    fc=[shutil.which('gfortran')]
    if not fc[0]:
        fc=[refs/'local/usr/bin/x86_64-linux-gnu-gfortran-14','-B/usr/lib/gcc/x86_64-linux-gnu/14/','-B/usr/libexec/gcc/x86_64-linux-gnu/14/']
    subprocess.run(fc+['-O3','-march=native','-ffixed-line-length-72','-fPIC','-c','kernel.f'],cwd=work,check=True)
if __name__=='__main__':
    if 'cpp' not in sys.argv:build()
    if 'fortran' not in sys.argv:
        subprocess.run(['g++','-march=native','-std=c++17','-O3','-fno-math-errno','-fPIC','-shared',root/'src/v5d5.cpp','kernel.o','-l:libgfortran.so.5','-o','q.new.so'],cwd=work,check=True)
        (work/'q.new.so').replace(work/'q.so')
