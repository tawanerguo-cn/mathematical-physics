"""Install nine extra smooth measurement bins and log each VEGAS sweep.
Only the analysis and histogram output are changed. GPL-3.0-or-later.
"""
import argparse
from pathlib import Path
from reference_prepare import prepare

def patch(tree):
    prepare(tree)
    hist=tree/'src/core/eerad3lib.f'
    old='      if (istat.eq.2) then\n         do i=1,iloc'
    new="""      if (istat.eq.2) then
         write(6,'(A,I3,50(1X,ES25.16))') 'NSREF',idhis,
     .        (bin(idhis,1,i),i=1,iloc)
         do i=1,iloc"""
    src=hist.read_text().replace(new,old)
    assert src.count(old)==1
    hist.write_text(src.replace(old,new))
    tgt=tree/'src/analyses/reference_eec.f90'
    src=tgt.read_text().replace('ib,im,obsn','ib,im,obsn,ibet')
    src=src.replace('call printhistdata()',"""ibet=bookhist('beta',0d0,9d0,9)
    call printhistdata()""")
    src=src.replace('real(8) :: w\n    integer :: i',"""real(8) :: w,be(0:8),pz(0:8),po(0:8),a,b
    integer, parameter :: c(0:8)=[1,8,28,56,70,56,28,8,1]
    integer :: i,k""")
    src=src.replace('  end subroutine fillhists',"""    be=0d0
    pz(0)=1d0
    po(0)=1d0
    do i=1,obsn
       a=zm(i)
       b=1d0-a
       do k=1,8
          pz(k)=pz(k-1)*a
          po(k)=po(k-1)*b
       enddo
       be=be+pw(i)*pz*po(8:0:-1)
    enddo
    do k=0,8
       call histoa(ibet,0.5d0+k,w*27d0*c(k)*be(k))
    enddo
  end subroutine fillhists""")
    assert 'integer, parameter :: c(0:8)' in src and "bookhist('beta'" in src
    tgt.write_text(src)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('tree',type=Path)
    patch(p.parse_args().tree.resolve())
