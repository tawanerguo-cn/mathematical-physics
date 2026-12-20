"""Polarization-averaged finite NNLO A/B kernels. Build from pinned release."""
from v5ad_limits import functions
from v5ad4 import fc,ROOT,loop_source
from pathlib import Path
import sys,subprocess,hashlib
WORK=ROOT/'build/v6ab'
def blocks(n):
    if n==4:
        for lname,letters in [('LA34','ab'),('LA','abcde'),('LB34','abcde'),('LC','abcdefghi')]:
            for letter in ['',*letters]:
                yield lname+letter,functions('Zqq/virtZQ.f',lname+letter)
        yield 'wrap',functions('Zqq/virtZQ.f','fLA34 fLA fLB34 fLC fua14 fuc14 ua14 uc14')
        yield 'sub4',functions('Zqq/aversub2ZQ.f','VS1bcN2 VS1bcN0')
    if n==5:
        for name in 'A345 A345p AB12354 AB14352 AB15234 AB15432 A345q AAAA'.split():
            yield name,functions('Zqq/treeZQ.f',name)
        yield 'sub5',functions('Zqq/aversub0ZQ.f','A345s A345ps ACs A345qs')+functions('Zqq/aversub1ZQ.f','A345dsA40t A345dsD40 AN0a AN0b AN0c A34Qds AAAAds Aqppq')
    yield 'ants',functions('core/ants.f','A30y5map sa30y5map sd30y5map A30y5 sa30y5 sd30y5 sf30y5 A40 C40 C40i A40tilde A30 sd30 sf30 D30 A31 A31t tilda31 sd31 FCA FCF Rli Rlog D40i D40a D40c A40i softfinite xsoftnew sprod sant')
    yield 'map',functions('core/kinematics.f','DAK DAK2 pmap5to4 pmap5to3 pmap5to4to3 pmap5to4to3C pmap5to4to3D pmap5to4to3K pmap4to3old')
    yield 'aux',functions('Zqq/treeZQ.f','T')+loop_source().replace('rescthr=1d-6','rescthr=1d-40')
    yield 'main'+str(n),(ROOT/f'src/v6ab{n}.f').read_text()+(ROOT/'src/v6ab.f').read_text()
def build(n,mode=10,opt='-O1'):
    assert mode in (8,10,16) and n in (4,5)
    WORK.mkdir(parents=True,exist_ok=True)
    objs=[]
    for tag,src in blocks(n):
        src=src.replace('3.141592653589793238d0','acos(-1d0)')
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
        flags=['-ffixed-line-length-72',opt,'-march=native','-fPIC','-fno-math-errno']
        if mode!=8:flags+=['-freal-8-real-'+str(mode),'-freal-4-real-'+str(mode)]
        stem=tag+'_'+hashlib.sha256((src+str(flags)).encode()).hexdigest()[:12]
        obj=stem+'.o'
        if not (WORK/obj).is_file():
            print('build',stem,flush=True)
            (WORK/(stem+'.f')).write_text(src)
            subprocess.run(fc()+flags+['-c',stem+'.f'],cwd=WORK,check=True)
        objs.append(obj)
    template=(ROOT/'src/v5c_moment.cpp').read_text().split('static vector<History> histories')[0]
    template=template.replace('W=10','W=24').replace('extern "C" void calc_(int*,V*,Real*);','')
    src=template+(ROOT/'src/v6ab.cpp').read_text()
    name='k'+str(n)+'_'+str(mode)
    (WORK/(name+'.cpp')).write_text(src)
    subprocess.run(['g++','-O3','-fPIC','-std=c++17','-march=native','-shared','-Wl,-z,defs',
        '-DEXTENDED='+str(int(mode!=8)),'-DNLEG='+str(n),name+'.cpp',*objs,
        '-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o',name+'.so'],cwd=WORK,check=True)
if __name__=='__main__':build(int(sys.argv[1]),int(sys.argv[2]),*sys.argv[3:])
