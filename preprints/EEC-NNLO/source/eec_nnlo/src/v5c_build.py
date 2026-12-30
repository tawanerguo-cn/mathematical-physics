"""Compile stand-alone C-layer kernels for the first C moment."""
from v5c_probe import WORK,ROOT,sources,fc
import hashlib,subprocess,sys

def main(src):
    s=src.replace('program cprobe','subroutine calc(n,q,out)')
    s=s.replace('      logical plot','      logical plot\n      dimension q(4,5),out(6)')
    s=s[:s.index('      do\n        read')]+'      p=q\n'+s[s.index('          do i=1,n'):]
    s=s.replace('        endif\n        if(n.eq.5)then','        if(n.eq.5)then',1)
    s=s.replace("          write(*,'(6(es46.36e3,1x))')rg,sg,dg,rq,sq,dq", "          out=(/rg,sg,dg,rq,sq,dq/)")
    a=s.index('          bqloop=')
    b=s.index('      function moment(')
    s=s[:a]+'''          out=(/rg,sg,0d0,rq-obs*qqloop/16d0,rqp,rqx/)
        endif
        return
      end

'''+s[b:]
    return s

def build(mode='double',opt='-O1'):
    assert mode in ('double','extended')
    blocks=sources()
    blocks['main']=main(blocks['main'])
    objs=[]
    for tag,src in blocks.items():
        src=src.replace('3.141592653589793238d0','acos(-1d0)')
        src=src.replace('do i=140,1,-1','do i=66,1,-1')
        flags=['-ffixed-line-length-72',opt,'-march=native','-fPIC','-fno-math-errno']
        if mode=='extended':flags+=['-freal-8-real-10']
        stem=tag+'_'+hashlib.sha256((src+str(flags)).encode()).hexdigest()[:12]
        obj=stem+'.o'
        if not (WORK/obj).is_file():
            (WORK/(stem+'.f')).write_text(src)
            subprocess.run(fc()+flags+['-c',stem+'.f'],cwd=WORK,check=True)
        objs.append(obj)
    subprocess.run(['g++','-O3','-fPIC','-std=c++17','-march=native','-shared',
        '-DEXTENDED='+str(int(mode=='extended')),ROOT/'src/v5c_moment.cpp',*objs,
        '-l:libgfortran.so.5','-lm','-o',mode+'.so'],cwd=WORK,check=True)

if __name__=='__main__':build(*sys.argv[1:])
