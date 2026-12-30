! Original EEC analysis for EERAD3 2.0. SPDX-License-Identifier: GPL-3.0-or-later
module analysis_mod
  implicit none
  integer :: ib,im,obsn
  real(8) :: zm(10),pw(10),moment(0:4)
contains
  subroutine initanalysis()
    implicit none
    integer, external :: bookhist
    ib=bookhist('eec',0d0,1d0,50)
    im=bookhist('moms',0d0,5d0,5)
    call printhistdata()
  end subroutine initanalysis

  subroutine ecuts_ana(npar,var,ipass)
    implicit none
    integer, intent(in) :: npar
    integer, intent(inout) :: ipass
    real(8), intent(inout) :: var
    real(8) :: ppar(4,5),ee,z,omz,sump,w,vi(3),vj(3)
    common/pcut/ppar
    integer :: i,j,k
    obsn=0
    moment=0d0
    var=0d0
    ipass=0
    if(any(ppar(4,1:npar)<=0d0))return
    sump=sum(ppar(4,1:npar))
    do i=1,npar-1
       vi=ppar(1:3,i)/ppar(4,i)
       do j=i+1,npar
          vj=ppar(1:3,j)/ppar(4,j)
          ee=ppar(4,i)*ppar(4,j)/sump**2
          z=0.25d0*sum((vi-vj)**2)
          omz=0.25d0*sum((vi+vj)**2)
          if(z>omz) z=1d0-omz
          if(z<=0d0.or.z>=1d0)cycle
          w=4d0*ee*z*omz
          obsn=obsn+1
          zm(obsn)=z
          pw(obsn)=w
          do k=0,4
             moment(k)=moment(k)+w
             w=w*z
          enddo
       enddo
    enddo
    var=moment(0)
    if(var>0d0)ipass=1
  end subroutine ecuts_ana

  subroutine fillhists(wgt,npar)
    implicit none
    real(8), intent(in) :: wgt
    integer, intent(in) :: npar
    real(8) :: w
    integer :: i
    ! Cache the last ecuts_ana record. An antenna mapped to 3 bodies may pass
    ! the original npar=4 to bino. Never read a fourth momentum here.
    if (moment(0)<=0d0) return
    w=wgt/moment(0)
    do i=1,obsn
       call histoa(ib,zm(i),w*pw(i))
    enddo
    do i=0,4
       call histoa(im,0.5d0+i,w*moment(i))
    enddo
  end subroutine fillhists
end module analysis_mod
