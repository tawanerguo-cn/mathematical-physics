# SPDX-License-Identifier: GPL-3.0-or-later
"""Pinned EERAD3 coefficients, using only hard kinematics. No subtraction or phase cuts."""
from pathlib import Path
import hashlib,subprocess,os,re
from v5dp_exchange import fortran,VIRT_HASH,ANTS
root=Path(__file__).resolve().parents[1]
work=root/'build/v20virt'
def source(quad=True):
    text=fortran('src/Zqq/virtZQ.f',VIRT_HASH)
    ants=fortran('src/core/ants.f',ANTS)
    code=text[text.index('      subroutine setup('):text.index('      function li2(')]
    code=code.replace('1.644934066848226d0','acos(-1d0)**2/6d0')
    code=code.replace('rescthr=1d-6','rescthr=1d-48')
    code+=r"""
      function li2(x)
      implicit real*8(a-z)
      integer i
      y=min(x,1d0-x)
      v=0d0
      do i=120,1,-1
         v=y*(v+1d0/i**2)
      enddo
      if(x.gt.0.5d0)then
         v=acos(-1d0)**2/6d0-v
         if(x.lt.1d0)v=v-log(x)*log(1d0-x)
      endif
      li2=v
      end
      subroutine vrsetup(s)
      implicit real*8(a-z)
      dimension s(6)
      call setup(s(1),s(2),s(3),s(4),s(5),s(6))
      end
      subroutine vrloop(i,j,k,m,s,w)
      implicit real*8(a-z)
      integer i,j,k,m
      dimension w(18),s(6)
      w(1)=fLA34(i,j,k,m)
      w(2)=fLA34(i,j,m,k)
      w(3)=fLA(i,j,k,m)
      w(4)=fLB34(i,j,k,m)
      w(5)=fLB34(i,j,m,k)
      w(6)=fLC(i,j,k,m)
      w(7)=fLB(i,j,k,m)
      w(8)=(fua14(i,j,k,m)+fua14(j,i,m,k))/2
      w(9)=(fub14(i,j,k,m)+fub14(j,i,m,k))/2
      w(10)=(fuc14(i,j,k,m)+fuc14(j,i,m,k))/2
      w(11)=ua12(i,j,k,m)+ua12(i,j,m,k)
     .     +ua12(j,i,k,m)+ua12(j,i,m,k)
      w(12)=ub12(i,j,k,m)+ub12(i,j,m,k)
     .     +ub12(j,i,k,m)+ub12(j,i,m,k)
      w(13)=uc12(i,j,k,m)+uc12(i,j,m,k)
     .     +uc12(j,i,k,m)+uc12(j,i,m,k)
      w(14)=(LNF(i,j,k,m)+LNF(i,j,m,k))/32
      w(15)=C40(s(1),s(2),s(3),s(4),s(5),s(6))
      w(16)=C40(s(1),s(5),s(4),s(3),s(2),s(6))
      w(17)=(fua14(i,j,m,k)+fua14(j,i,k,m))/2
      w(18)=(fub14(i,j,m,k)+fub14(j,i,k,m))/2
      end
"""
    code+=re.search(r'^      real\(8\) function C40\(.*?^      end\s*$',ants,re.M|re.S)[0]+'\n'
    code+=text[text.index('      function fLA34('):]
    assert code.count('7**s12')==1
    return code.replace('7**s12','7*s12').replace('do i=120','do i='+('120' if quad else '70'))
def build(quad=True,opt='-O1',link=True):
    work.mkdir(parents=True,exist_ok=True)
    name='quad' if quad else 'extended'
    flags=['-ffixed-line-length-72',opt,'-march=native','-fno-math-errno','-w']
    p='16' if quad else '10'
    flags+=['-freal-4-real-'+p,'-freal-8-real-'+p]
    code=source(quad)
    # Compile each unit independently so the peak RAM is fixed by the largest function.
    head=code[:code.index('      function fLA34(')]
    rest=code[len(head):]
    pieces=[head]
    group=''
    for part in re.split(r'(?=^      function )',rest,flags=re.M):
        if len(part)+len(group)>99000 and group:
            pieces.append(group);group=''
        group+=part
    pieces.append(group)
    objs=[]
    for i,t in enumerate(pieces):
        stem=name+str(i)+'_'+hashlib.sha256((str(flags)+t).encode()).hexdigest()[:12]
        obj=stem+'.o'
        if not (work/obj).exists():
            (work/(stem+'.f')).write_text(t,encoding='utf-8')
            subprocess.run(['gfortran',*flags,'-c',stem+'.f'],cwd=work,check=True)
            print('compiled',i+1,'/',len(pieces),name,flush=True)
        objs.append(obj)
    if link:
        from v9cone_b import code as generate
        from v11weight import delta
        (work/'kernels.hpp').write_text(generate(3)+delta(),encoding='utf-8')
        cmd=['g++','-std=gnu++17','-march=x86-64','-O3','-fno-math-errno','-I.','-I../../src','../../src/v20virt.cpp']
        if quad:cmd+=['-DQUAD']
        subprocess.run([*cmd,*objs,'-lgfortran','-lquadmath','-o',name+'.exe'],cwd=work,check=True)
if __name__=='__main__':
    import sys
    build('--fast' not in sys.argv,link='--objects' not in sys.argv)

