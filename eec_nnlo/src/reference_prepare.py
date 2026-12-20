"""Configure the EERAD3 v2 reference run in a user-owned build tree."""
from pathlib import Path
import argparse, shutil

SHORTCUT = """c     Work reference patch: colour_layer=6 only. All terms except
c     F20+F11+FR cancel or have other colours. No 2dHPL needed.
         if (nloop.eq.-2.and.icol.eq.6) then
            ell13 = dlog(s13)
            ell23 = dlog(s23)
            fnf=182d0/81d0 - 4d0*zeta2/9d0
     .           - 2d0/3d0*(ell13+ell23)
     .           + (ell13**2+ell23**2)/9d0
            sig3ZQ = cflo*(as/2d0/pi)**3*tr**2
     .           *T(s12,s13,s23)*2d0*fnf
            return
         endif
"""
def prepare(tree,fast=False):
    root=Path(tree)/'src'
    target=root/'analyses'/'reference_eec.f90'
    shutil.copyfile(Path(__file__).with_name('reference_eec.f90'),target)
    hist=root/'core'/'eerad3lib.f'
    h=hist.read_text()
    old='111  format(f11.6,f11.6,1pe12.4,1pe12.4,1pe12.4)'
    new='111  format(f11.6,f11.6,3(1x,1pe23.14))'
    if h.count(old)==1:
        hist.write_text(h.replace(old,new))
    elif h.count(new)!=1:
        raise ValueError('Unexpected histogram source')
    sig=root/'Zqq'/'sigZQ.f'
    src=sig.read_text()
    needle='         call tjme20(s13,s23,A20a,B20a,C20a,D20a,E20a,F20a,G20a)'
    if src.count(needle)!=1:
        raise ValueError('Unexpected Zqq source')
    orig=src.replace(SHORTCUT,'')
    new=orig.replace(needle,SHORTCUT+needle) if fast else orig
    # No one-loop box functions in colour-6 RV. The expensive common
    # block initialisation is unused and can be skipped in this layer.
    setup='         call setup(s12,s13,s14,s23,s24,s34)'
    guarded='         if (icol.ne.6) call setup(s12,s13,s14,s23,s24,s34)'
    new=new.replace(guarded,setup)
    if new.count(setup)!=1:
        raise ValueError('Unexpected RV source')
    if fast: new=new.replace(setup,guarded)
    if new!=src: sig.write_text(new)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tree')
    p.add_argument('--fast',action='store_true')
    a=p.parse_args()
    prepare(a.tree,a.fast)
