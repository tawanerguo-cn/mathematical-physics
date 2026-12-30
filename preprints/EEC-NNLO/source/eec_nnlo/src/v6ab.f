      subroutine ecuts(n,x,i)
      implicit real*8(a-h,o-z)
      common/pcut/ppar(4,5)
      call storemom(n,ppar)
      x=1d0
      i=1
      end
      subroutine distrib(x)
      implicit real*8(a-h,o-z)
      x=1d0
      end
      subroutine bino(i,x,j)
      implicit real*8(a-h,o-z)
      call storewt(x)
      end
      function rli2(x)
      implicit real*8(a-z)
      rli2=li2(x)
      end
      function dot(a,b)
      implicit real*8(a-h,o-z)
      dimension a(4),b(4)
      dot=a(4)*b(4)-sum(a(1:3)*b(1:3))
      end
