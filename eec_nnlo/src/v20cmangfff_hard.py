"""Arb H3 controls at the additional fixed angles used to test H4 quadrature."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    import v20rfseven_guard as g
    g.install(890)
import v20hard as h3
from v20cmangfff import get,P,save
def run(z):
    path=f'v20cmangfff_{z}_hard'
    if (P/(path+'.json')).exists():return get(path)
    v=h3.enclose(str(z),9)
    assert float(v[0].rad())<1.e-9
    print(z,'H3',v[0],flush=True)
    q=dict(z=z,H3=float(v[0].mid()),enclosure=v[0].str(20))
    save(path,q)
    return q
if __name__=='__main__':
    for s in sys.argv[1:]:run(float(s))
