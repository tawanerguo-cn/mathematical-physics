      subroutine calc(q,r)
      implicit real*8(a-h,l,m,o-z)
      common/yij4/y(4,4)
      common/pmom/p(4,5)
      common/plots/plot
      dimension q(4,5),r(9)
      logical plot
      plot=.true.
      p=q
      do i=1,4
        do j=1,4
          y(i,j)=p(4,i)*p(4,j)*sum((p(1:3,i)/p(4,i)
     .               -p(1:3,j)/p(4,j))**2)
        enddo
      enddo
      a=y(1,2)
      b=y(1,3)
      c=y(1,4)
      d=y(2,3)
      e=y(2,4)
      f=y(3,4)
      call setup(a,b,c,d,e,f)
      aa=A40(a,b,c,d,e,f)
      ab=A40(a,c,b,e,d,f)
      u=A40tilde(a,b,c,d,e,f)
      x=C40(a,b,c,d,e,f)
      ff0=(fLA34(1,2,4,8)+fLA34(1,2,8,4))/2d0
     .     -(5d0*log(b*e)/3d0+11d0*log(f)/6d0)*aa
     .     -(5d0*log(c*d)/3d0+11d0*log(f)/6d0)*ab
      ff2=fLA(1,2,4,8)+fLB34(1,2,4,8)+fLB34(1,2,8,4)
     .     -fLC(1,2,4,8)-3d0*log(a)*(aa+ab-u)
     .     -10d0*log(b*c*d*e)*u/3d0
      ff2x=(fuc14(1,2,4,8)-fua14(1,2,4,8))/2d0
     .     +(3d0*log(b*e)+4d0*log(f)/3d0-62d0/9d0)*x
      r=0d0
      r(1)=((aa+ab)*(34d0/3d0+73d0/12d0)+ff0)/8d0
      r(4)=(-(aa+ab)*19d0/4d0-u*(68d0/3d0-19d0/4d0)
     .      -ff2/2d0)/8d0
      r(7)=(ff2x-19d0*x)/4d0
      call chan(0)
      r(2)=-VS1bcN2(1,2,3,4,-1d0/8d0)/8d0
      call chan(1)
      r(5)=-VS1bcN0(1,2,3,4,-1d0/8d0)/8d0
      end
