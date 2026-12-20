"""Jacobian moments for all H4 maps and repeated Fff-specific evaluations."""
from v20ninepair_base import single
if __name__=='__main__':single()
from v20ninepair_grid import grid,calibrator,calibration,read,SIDES
import numpy as np

def run():
    f=calibrator();d=read()
    maxerr=0
    for z in SIDES:
        for part in range(6):
            (x,y,r,a),w=grid(z,part,16,8,(1.,1.,1.),4)
            J=w*x*y
            for v,ref in ((1.,1.),(x,.5),(y,.5),(r,.5),(x*y*r,.125),
                          (x*x*y*y*r*r,1/27),(np.cos(a),0.)):
                err=abs(np.sum(J*v)-ref)
                maxerr=max(maxerr,err)
                if err>1e-7:raise AssertionError((z,part,ref,err))
        h=d['h4'][str(z)]
        for k,t in h['grids'].items():
            if 'bulk'not in t:continue
            ref=calibration(z,t['n'],t['m'],t.get('map',0),f,tuple(t['ex']))
            old=np.array(t['bulk'])[:,5]
            gap=float(abs(ref-old).max())
            print(z,k,'Fff max deviation in one sector',gap,flush=True)
            if gap>1.e-4:raise ArithmeticError((z,ref-old))
    print('maximum moment error',maxerr,flush=True)
if __name__=='__main__':run()
