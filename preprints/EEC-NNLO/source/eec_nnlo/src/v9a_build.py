"""Compile isolated A layer from the same verified reference used by v6ab."""
from v6ab_build import ROOT,functions,fc,blocks
import subprocess as sp,sys,hashlib
WORK=ROOT/'build/a9'
OLD=ROOT/'build/v7a'
def build(mode,tail=0,win=False):
    WORK.mkdir(parents=True,exist_ok=True)
    objs=[]
    for key,src in blocks(5):
        if key in ('A345','ants','map','aux'):pass
        elif key=='main5':
            src=src[:src.index('      r(4)')]+src[src.index('      call chan(0)'):src.index('      call chan(1)')]+'      end\n'+src[src.index('      subroutine ecuts'):]
        elif key=='sub5':
            src=functions('Zqq/aversub0ZQ.f','A345s')+functions('Zqq/aversub1ZQ.f','A345dsA40t A345dsD40 Aqppq')
        else:continue
        flags=['-ffixed-line-length-72','-O2','-march=native','-fPIC','-fno-math-errno']
        if mode!=8:flags+=['-freal-8-real-'+str(mode),'-freal-4-real-'+str(mode)]
        if mode==16 and key=='main5':
            src=src.replace('subroutine calc(q,r)','subroutine calc128(q,r)').replace('call storemom(n,ppar)','call storemom(n,real(ppar,10))').replace('call storewt(x)','call storewt(real(x,10))')
            src+="""
      subroutine calc(q,r)
      real(10) q(4,5),r(9)
      real(16) p(4,5),s(9)
      p=q
      call calc128(p,s)
      r=s
      end
"""
        stem=key+'_'+hashlib.sha256((src+str(flags)).encode()).hexdigest()[:12]
        obj=stem+'.o'
        if (OLD/obj).is_file():objs.append(str(OLD/obj));continue
        if not (WORK/obj).is_file():
            (WORK/(stem+'.f')).write_text(src)
            sp.run(fc()+flags+['-c',stem+'.f'],cwd=WORK,check=True)
        objs.append(obj)
    base=(ROOT/'src/v5c_moment.cpp').read_text().split('static vector<History> histories')[0].replace('extern "C" void calc_(int*,V*,Real*);','')
    # variable powers in each antenna
    base=base.replace('if(a==3)y*=u,z*=v;','if(a==4)y*=y,z*=z;').replace('cbrt(yz)/(9*yz)','sqrt(sqrt(yz))/(16*yz)')
    old=(ROOT/'src/v6ab.cpp').read_text()
    base+=old[old.index('struct Gg'):old.index('static constexpr double wmix')]
    base+=old[old.index('static bool twirl'):old.index('static void smooth')].replace('for(Real cut:{1.e-7,1.e-6,1.e-5,1.e-4,1.e-3})','for(Real cut=1.e-13;cut<.011;cut*=10)')
    base=base.replace('low=1.e-6','low=1.e-8')
    base=base.replace('if(a==4)y*=y,z*=z;', 'if(a==4)y*=y,z*=z; if(a==6)y*=(.001L+.999L*y),z*=(.001L+.999L*z);')
    base=base.replace('return (a==2?', '''if(a==6){
    auto f=[](Real t){return .5L/sqrt(.000001L+3.996L*t)*sqrt((.001L+sqrt(.000001L+3.996L*t))/(2*t));};
    return f(A/S)*f(B/U)/U;
  }
  return (a==2?''')
    base+=(ROOT/'src/v7a.cpp').read_text().split('static vector<History> paths')[0]
    base+=(ROOT/'src/v9a.cpp').read_text()
    stem='a'+str(mode)+'_'+str(tail)+'_'+str(win)
    (WORK/(stem+'.cpp')).write_text(base)
    sp.run(['g++','-O3','-DWINDOW='+str(int(win)),'-DBALANCE='+str(int(win==2)),'-DTAIL='+str(int(tail)),'-I'+str(ROOT/'src'),'-fPIC','-std=c++17','-march=native','-shared','-Wl,-z,defs','-DEXTENDED='+str(int(mode!=8)),'-DNLEG=5',stem+'.cpp',*objs,'-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o',stem+'.so'],cwd=WORK,check=True)
if __name__=='__main__':build(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 0,2 if 'balance' in sys.argv else int(len(sys.argv)>3))
