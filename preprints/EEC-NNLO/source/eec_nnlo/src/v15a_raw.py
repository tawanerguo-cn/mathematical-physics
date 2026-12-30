"""Direct first-soft logarithm with the archived seven raw soft terms, no tilt difference."""
import tempfile
import numpy as np
import ctypes as ct
import v7rv_rr as rr
def run(power=16,count=12):
    # v7rv_rr already implements both tilted and uniform terms.
    # Isolate k=2 at fixed xi and change dxi/xi to coefficient of log(1/xi_cut).
    driver,work=rr.DRIVER,rr.WORK
    with tempfile.TemporaryDirectory() as d:
        rr.WORK=work.__class__(d)
        rr.DRIVER=driver.replace('do k=1,2','do k=2,2').replace('xi=x(1,i)','xi=0.5d0').replace('*si*xi*(1-fk)','*si*xi*xi*(1-fk)')
        try:return rr.run(power,count)
        finally:rr.DRIVER=driver;rr.WORK=work
if __name__=='__main__':
    out=run(17,16)
    (rr.ROOT/'results/v15a_raw.json').write_text(rr.json.dumps(out,indent=1)+'\n')
