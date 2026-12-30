"""Quadruple precision evaluation of C (1/N^2), independent uncut events."""
from pathlib import Path
from mpmath import mp
from itertools import combinations
import hashlib,subprocess,json
from v5ad_limits import functions,make
from v5ad4 import loop_source,fc

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v5c'
MAIN=r'''
      program cprobe
      implicit real*8(a-h,l,m,o-z)
      common/yij5/y(5,5)
      common/yij4/v(4,4)
      common/pmom/p(4,5)
      common/plots/plot
      logical plot
      plot=.false.
      do
        read(*,*,end=100)n,p
        if(n.eq.0)then
          a=p(1,1)
          b=p(2,1)
          c=p(3,1)
          d=p(4,1)
          e=p(1,2)
          f=p(2,2)
          obs=1d0
        else
          do i=1,n
            do j=1,n
              y(i,j)=p(4,i)*p(4,j)*sum((p(1:3,i)/p(4,i)
     .                  -p(1:3,j)/p(4,j))**2)
            enddo
          enddo
          a=y(1,2)
          b=y(1,3)
          c=y(1,4)
          d=y(2,3)
          e=y(2,4)
          f=y(3,4)
          obs=moment(n,p)
        endif
        if(n.eq.5)then
          g=y(1,5)
          h=y(2,5)
          u=y(3,5)
          w=y(4,5)
          rg=obs*A345q(a,b,c,g,d,e,h,f,u,w)/192d0
          rq=-obs*AAAA(a,b,c,g,d,e,h,f,u,w)/16d0
          sg=A345qs(1,2,3,4,5,0d0)/192d0
          sq=-AAAAs(1,2,3,4,5,0d0)/16d0
          dg=A345qds(1,2,3,4,5,0d0)/192d0
          dq=-AAAAds(1,2,3,4,5,0d0)/16d0
          write(*,'(6(es46.36e3,1x))')rg,sg,dg,rq,sq,dq
        else
          v=y(1:4,1:4)
          call setup(a,b,c,d,e,f)
          gg=A40tilde(a,b,c,d,e,f)
          qq=C40(a,b,c,d,e,f)
          qqp=C40(a,e,d,c,b,f)
          qqx=C40(f,e,d,c,b,a)
          ggloop=LB(1,2,4,8)/16d0
          qqloop=(ua14(1,2,4,8)+ub14(1,2,4,8))/4d0
          lg=log(a)
          lq=log(a*c*d/(b*e*f))
          rg=obs*(ggloop+(19d0/4d0-1.5d0*lg)*gg)/8d0
          sg=0d0
          if(n.eq.4)sg=VS1bc1oN2(1,2,3,4,0d0)/8d0
          rq=obs*(qqloop+(38d0-6d0*lq)*qq)/8d0
          rqp=obs*(qqloop+(38d0-6d0*lq)*(qq+qqp)/2d0)/8d0
          rqx=obs*(qqloop+(38d0-6d0*lq)*(qq+qqx)/2d0)/8d0
          bqloop=(ua14(1,2,4,8)-uc14(1,2,4,8))/4d0
          bql=1.5d0*log(b*e)+2d0/3d0*log(f)-31d0/9d0
          bq=obs*((-38d0+4d0*bql)*qq+bqloop)/8d0
          write(*,'(13(es46.36e3,1x))')rg,sg,rq,rqp,rqx,
     .                               gg,qq,ggloop,qqloop,bq,bqloop,
     .                   rq-obs*qqloop/16d0,bq-obs*bqloop/16d0
        endif
      enddo
 100  end

      function moment(n,p)
      implicit real*8(a-h,m,o-z)
      real*8 p(4,5)
      moment=0d0
      do i=1,n
        do j=1,i-1
          z=sum((p(1:3,i)/p(4,i)-p(1:3,j)/p(4,j))**2)/4d0
          moment=moment+4d0*p(4,i)*p(4,j)*z*(1d0-z)
        enddo
      enddo
      end

      subroutine ecuts(n,x,i)
      implicit real*8(a-h,m,o-z)
      common/pcut/ppar(4,5)
      x=moment(n,ppar)
      i=1
      end

      subroutine distrib(x)
      implicit real*8(a-h,o-z)
      x=1d0
      end

      subroutine bino(i,x,j)
      implicit real*8(a-h,o-z)
      stop 'unexpected plot'
      end

      function rli2(x)
      implicit real*8(a-z)
      rli2=li2(x)
      end
'''

def sources():
    WORK.mkdir(parents=True,exist_ok=True)
    blocks={
      'rrg':functions('Zqq/treeZQ.f','A345q'),
      'rrq':functions('Zqq/treeZQ.f','AAAA'),
      'sub':functions('Zqq/treeZQ.f','T')+
            functions('core/ants.f','A30y5map sa30y5map A30y5 C40 C40i A40tilde A30 tilda31')+
            functions('core/kinematics.f','DAK DAK2 pmap5to4 pmap5to3 pmap5to4to3 pmap4to3old')+
            functions('Zqq/aversub0ZQ.f','A345qs AAAAs')+
            functions('Zqq/aversub1ZQ.f','A345qds AAAAds Aqppq')+
            functions('Zqq/aversub2ZQ.f','VS1bc1oN2'),
      'rvq':functions('Zqq/virtZQ.f','ua14 ub14 uc14'),
      'aux':loop_source().replace('rescthr=1d-6','rescthr=1d-40'),
      'main':MAIN}
    for l in ['',*'abcdefghi']:
        blocks['rvg'+l]=functions('Zqq/virtZQ.f','LB'+l)
    return blocks

def build():
    objs=[]
    for tag,src in sources().items():
        src=src.replace('3.141592653589793238d0','acos(-1d0)')
        stem=tag+'_'+hashlib.sha256(src.encode()).hexdigest()[:12]
        obj=stem+'.o'
        if not (WORK/obj).is_file():
            (WORK/(stem+'.f')).write_text(src)
            subprocess.run(fc()+['-ffixed-line-length-72','-O0','-freal-8-real-16','-c',stem+'.f'],cwd=WORK,check=True)
        objs.append(obj)
    subprocess.run(['gcc',*objs,'-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o','cprobe'],cwd=WORK,check=True)
    return WORK/'cprobe'

def run(prog,inputs):
    def line(p):
        if isinstance(p,tuple):
            n=0
            row=list(p)+[0]*14
        else:
            n=len(p)
            row=[v for k,h in p for v in (*k,h)]+[0]*(20-4*n)
        return str(n)+' '+' '.join(mp.nstr(v,45) for v in row)
    text='\n'.join(map(line,inputs))+'\n'
    data=subprocess.check_output([prog],input=text,text=True)
    out=[mp.matrix(list(map(mp.mpf,s.split()))) for s in data.splitlines()]
    assert len(out)==len(inputs)
    return out

if __name__=='__main__':
    print(build())
