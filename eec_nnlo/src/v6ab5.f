      subroutine calc(q,r)
      implicit real*8(a-h,l,m,o-z)
      real*8 jfour
      common/yij5/y(5,5)
      common/pmom/p(4,5)
      common/plots/plot
      dimension q(4,5),r(9)
      logical plot
      plot=.true.
      p=q
      do i=1,5
        do j=1,5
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
      g=y(1,5)
      h=y(2,5)
      u=y(3,5)
      w=y(4,5)
      r(1)=(A345(a,b,c,g,d,e,h,f,u,w)
     .       +A345(a,g,c,b,h,e,d,w,u,f))/64d0
      r(4)=-(A345p(a,b,c,g,d,e,h,f,u,w)
     .       +A345p(a,c,b,g,e,d,h,f,w,u))/64d0
     .       +A345q(a,b,c,g,d,e,h,f,u,w)/192d0
      r(7)=(jfour(a,b,c,g,d,e,h,f,u,w)
     .       +jfour(a,e,d,h,c,b,g,f,w,u))/32d0
      call chan(0)
      r(2)=-(A345s(1,2,3,4,5,-1d0/32d0)
     .      +A345s(1,2,5,4,3,-1d0/32d0))/32d0
      r(3)=-(A345dsA40t(1,2,3,4,5,-1d0/128d0)
     .      +A345dsD40(1,2,3,4,5,-1d0/128d0)
     .      +A345dsA40t(2,1,3,4,5,-1d0/128d0)
     .      +A345dsD40(2,1,3,4,5,-1d0/128d0))/128d0
      call chan(1)
      r(5)=A345ps(1,2,3,4,5,1d0/32d0)/32d0
     .      -A345qs(1,2,3,4,5,-1d0/192d0)/192d0
      r(6)=(AN0a(1,2,3,4,5,1d0/64d0)
     .      +AN0a(1,2,4,3,5,1d0/64d0))/64d0
     .      +(AN0b(1,2,3,4,5,1d0/96d0)
     .      +AN0b(1,2,4,3,5,1d0/96d0))/96d0
     .      -A34Qds(1,2,3,4,5,-1d0/192d0)/192d0
      call chan(2)
      r(8)=ACs(1,2,3,4,5,1d0/16d0)/16d0
      call chan(1)
      temp=-(AN0c(1,2,3,4,5,-1d0/16d0)
     .       +AN0c(1,2,4,3,5,-1d0/16d0))/16d0
      call chan(2)
      r(6)=r(6)+temp
      r(9)=-(AAAAds(1,2,3,4,5,-1d0/32d0)
     .       +AAAAds(2,1,4,3,5,-1d0/32d0))/32d0
      end

      function jfour(a,b,c,g,d,e,h,f,u,w)
      implicit real*8(a-h,j,o-z)
      jfour=AB12354(a,b,c,g,d,e,h,f,u,w)
     .       +AB14352(a,b,c,g,d,e,h,f,u,w)
     .       +AB15234(a,b,c,g,d,e,h,f,u,w)
     .       +AB15432(a,b,c,g,d,e,h,f,u,w)
     .       -AAAA(a,b,c,g,d,e,h,f,u,w)
      end
