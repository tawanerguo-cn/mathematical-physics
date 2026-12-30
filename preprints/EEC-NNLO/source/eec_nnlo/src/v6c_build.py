"""Generate EEC signed-event callbacks from the archived EERAD3 functions."""
import subprocess, hashlib, sys
from v5c_probe import sources, ROOT, fc
from v5c_build import main as old_main
WORK=ROOT/'build/v6c'

def events(src):
    main=old_main(src)
    main=main[:main.index('      function moment')]+'''
      subroutine ecuts(n,x,i)
      implicit real*8(a-h,m,o-z)
      common/klegs/ilen
      ilen=n
      i=1
      x=1d0
      end
      subroutine bino(i,x,j)
      implicit real*8(a-h,m,o-z)
      common/pcut/ppar(4,5)
      common/klegs/ilen
      common/kcoef/scale
      call w6(ilen,ppar,x*scale)
      end
'''+main[main.index('      subroutine distrib'):main.index('      subroutine bino')]+main[main.index('      function rli2'):]
    main=main.replace('      plot=.false.', '      common/kcoef/scale\n      plot=.true.').replace('obs=moment(n,p)','obs=1d0')
    for line,s in [('sg=A345qs','-1d0/192d0'),('sq=-AAAAs','1d0/16d0'),('dg=A345qds','-1d0/192d0'),('dq=-AAAAds','1d0/16d0'),('if(n.eq.4)sg','-1d0/8d0')]:
        main=main.replace('          '+line,'          scale='+s+'\n          '+line)
    main=main.replace(',0d0)/',',1d0)/')
    main=main.replace('          out=(/rg,sg,dg','          call w6(n,p,rg+rq)\n          out=(/rg,sg,dg')
    main=main.replace('          out=(/rg,sg,0d0','          call w6(n,p,rg+rq-qqloop/16d0)\n          out=(/rg,sg,0d0')
    return main.replace("rqp,rqx/)", "qqloop/16d0,rqx/)")

def compile_all(q):
    WORK.mkdir(exist_ok=True,parents=True)
    objs=[]
    for tag,src in sources().items():
        if tag=='main':src=events(src)
        src=src.replace('3.141592653589793238d0','acos(-1d0)')
        if not q:src=src.replace('do i=140,1,-1','do i=66,1,-1')
        flags=['-ffixed-line-length-72','-O0' if q else '-O1','-march=native','-fPIC','-fno-math-errno','-freal-8-real-'+('16' if q else '10')]
        stem=tag+'_'+hashlib.sha256((src+str(flags)).encode()).hexdigest()[:12]
        obj=stem+'.o'
        if not (WORK/obj).is_file():
            (WORK/(stem+'.f')).write_text(src)
            subprocess.run(fc()+flags+['-c',stem+'.f'],cwd=WORK,check=True)
        objs.append(obj)
    base=(ROOT/'src/v5c_moment.cpp').read_text()
    base=base[:base.index('extern "C" int scan')]
    base=base.replace('using Real=long double;', '''#if QUAD
#include <quadmath.h>
using Real=__float128;
#define sqrt sqrtq
#define cbrt cbrtq
#define sin sinq
#define cos cosq
#else
using Real=long double;
#endif''')
    base=base.replace('M_PI','PI6').replace('constexpr int W=10;','const Real PI6=3.141592653589793238462643383279502884Q;')
    base=base.replace('1e-9+(1-1e-9)*x[1]*x[1]','(Real)x[1]*x[1]').replace('   if(t<=1e-9)return 0;', '').replace('(t-1e-9)*(1-1e-9)','t')
    # Uniform exponent 3/2 for RV only. 5-particle maps retain the square.
    base=base.replace('a.emit(p,x[1],x[2],0,2);b.emit(p,x[3],x[4],x[5],2);','''if(n==4){
      auto f=[](Real y){return sqrt(y*sqrt(y));};
      a.emit(p,f(x[1]),f(x[2]),0,2);b.emit(p,f(x[3]),f(x[4]),x[5],2);
    }else{a.emit(p,x[1],x[2],0,2);b.emit(p,x[3],x[4],x[5],2);}''')
    base=base.replace('b.density(s,2,sp)','b.density(s,n==4?1:2,sp)').replace('a.density(s,2)','a.density(s,n==4?1:2)')
    base=base.replace('cbrt(yz)/(9*yz)','4/(9*cbrt(yz))')
    base=base.replace('struct History {','static bool squared;\nstruct History {')
    base=base.replace('if(n==4){\n      auto f=', 'if(n==4&&!squared){\n      auto f=')
    base=base.replace('n==4?1:2','n==4&&!squared?1:2')
    (WORK/'gen.hpp').write_text(base)
    subprocess.run(['g++','-O3','-fPIC','-std=gnu++17','-march=native','-shared','-I.','-DEXTENDED=1','-DQUAD='+str(int(q)),ROOT/'src/v6c.cpp',*objs,'-Wl,-Bsymbolic','-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o','q.so' if q else 'l.so'],cwd=WORK,check=True)

if __name__=='__main__':
    for q in (0,1):compile_all(q)
