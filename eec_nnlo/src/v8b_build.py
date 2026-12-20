"""Build B-only shells from checked v6 and v7 code; use independent spin twirl."""
from v6ab_build import ROOT,fc,blocks,WORK as OLD
import subprocess as sp,sys,hashlib
WORK=ROOT/'build/b8'
def build(n,mode):
    WORK.mkdir(parents=True,exist_ok=True)
    objs=[]
    for tag,src in blocks(n):
        src=src.replace('3.141592653589793238d0','acos(-1d0)')
        if tag=='main'+str(n):
            src=src[:src.index('      ff0=' if n==4 else '      r(1)=')]+src[src.index('      ff2=' if n==4 else '      r(4)='):]
            if n==4:src=src[:src.index('      r(1)=')]+src[src.index('      r(4)='):]
            src=src[:src.index('      call chan(0)')]+src[src.index('      call chan(1)'):]
        if mode==16 and tag=='main'+str(n):
            src=src.replace('subroutine calc(q,r)','subroutine calc128(q,r)')
            src=src.replace('call storemom(n,ppar)','call storemom(n,real(ppar,10))')
            src=src.replace('call storewt(x)','call storewt(real(x,10))')
            src+="""
      subroutine calc(q,r)
      real(10) q(4,5),r(9)
      real(16) p(4,5),s(9)
      p=q
      call calc128(p,s)
      r=s
      end
"""
        if mode!=16:src=src.replace('do i=140,1,-1','do i=66,1,-1')
        flags=['-ffixed-line-length-72','-O0' if mode==16 else '-O1','-march=native','-fPIC','-fno-math-errno']
        if mode!=8:flags+=['-freal-8-real-'+str(mode),'-freal-4-real-'+str(mode)]
        stem=tag+'_'+hashlib.sha256((src+str(flags)).encode()).hexdigest()[:12]
        obj=stem+'.o'
        if (OLD/obj).is_file(): objs.append(str(OLD/obj));continue
        if not (WORK/obj).is_file():
            (WORK/(stem+'.f')).write_text(src)
            sp.run(fc()+flags+['-c',stem+'.f'],cwd=WORK,check=True)
        objs.append(obj)
    template=(ROOT/'src/v5c_moment.cpp').read_text().split('static vector<History> histories')[0]
    template=template.replace('W=10','W=24').replace('extern "C" void calc_(int*,V*,Real*);','')
    old=(ROOT/'src/v6ab.cpp').read_text()
    src=template+old[old.index('struct Gg'):old.index('static void draw')]+old[old.index('static bool twirl'):old.index('// Rotate the four-particle recoil')]
    if n==4:
        draw=(ROOT/'src/v7rv_shell.cpp').read_text()
        draw=draw.replace('else w*=4/.39;', '''else {
           // Do not assume the qq' exchange labels are symmetric
           int h=int((x[1]-.61)*4/.39);
           i=h%2;l=1-i;j=2+h/2;k=5-j;w*=4/.39;
         }''').replace('out[3+k]=w*val[k]','out[3+k]=w*val[k+10]')
        draw=draw.replace('.61','.35').replace('.58','.32').replace('.39','.65')
        draw=draw.replace('  Step{i,j,k}.emit','  event pre=p;Step{i,j,k}.emit')
        draw=draw.replace('if(twirl(p,s,mn)){', 'if(r!=2){p=pre;Step{i,j,k}.emit(p,sqrt(m/S),sqrt(z),x[5]+.5L,2);} if((r==2&&twirl(p,s,mn))||(r!=2&&s.fill(p,4)==s.s[i][j])){')
        draw=draw.replace('s.fill(p,4)==s.s[i][j]', '(mn=s.fill(p,4),mn==s.s[i][j])')
        src+=draw.replace("k=0;k<10;k++)val","k=10;k<20;k++)val")
    else:
        a=(ROOT/'src/v7a.cpp').read_text()
        src=src.replace('if(a==3)y*=u,z*=v;','if(a==4)y*=y,z*=z; if(a==6)y*=(.001L+.999L*y),z*=(.001L+.999L*z);').replace('cbrt(yz)/(9*yz)','sqrt(sqrt(yz))/(16*yz)')
        src=src.replace('return (a==2?', '''if(a==6){
            auto f=[](Real t){return .5L/sqrt(.000001L+3.996L*t)*sqrt((.001L+sqrt(.000001L+3.996L*t))/(2*t));};
            return f(A/S)*f(B/U)/U;
          }
          return (a==2?''')
        src+=a[a.index('static vector<History> paths'):a.index('extern "C" void run')].replace('mix=.25,mgg=.125','mix=.125,mgg=0')
        src+="""
#include "v8b_mix.hpp"
extern "C" void run(int count,double*x,double*out,int lo,int hi){
 init();
 for(int t=0;t<count;t++,x+=9,out+=13){
   event p=mixed_draw(x);Inv s={};Real m=s.fill(p,5);out[0]=m;
   if(m<=pow(10.L,-hi)||m>pow(10.L,-lo))continue;
   Real prob=mixed_density(s);Real val[22]={};
   eval(p,val);
   if(pair_turn(p,s,m)){
     Real alt[22]={};eval(p,alt);Inv a{};a.fill(p,5);prob=(prob+mixed_density(a))/2;
     for(int k=10;k<=20;k++)val[k]=(val[k]+alt[k])*.5L;
   }
   out[1]=val[20]/prob;out[2]=1/prob;
   for(int k=0;k<10;k++)out[3+k]=val[10+k]/prob;
 }
}
"""
    name='k'+str(n)+'_'+str(mode)
    (WORK/(name+'.cpp')).write_text(src)
    sp.run(['g++','-O3','-fPIC','-std=c++17','-march=native','-shared','-Wl,-z,defs',
        '-DEXTENDED='+str(int(mode!=8)),'-DNLEG='+str(n),'-DTAIL=2','-I'+str(ROOT/'src'),name+'.cpp',*objs,
        '-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o',name+'.so'],cwd=WORK,check=True)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        for mode in (10,16):build(n,mode)
