"""Leading collision of two disjoint angular poles. Project on transverse component parallel to the event plane."""
from v8double import *
import inspect
def weighted():
    # h = 1-e. Parallel angular ratio from the constrained Riesz integral.
    env=dict(globals(),L=(3-m)/2)
    src=inspect.getsource(monomial).replace('4*xx*H*B*m','4*xx*H*B*L*m*m').replace('4*yy*H*A*m','4*yy*H*A*L*m*m').replace('4*xx*yy*A*B*m','4*xx*yy*A*B*(L*L+(m-1)/4)*m*m').replace('8*xx*yy*H*A*B','8*xx*yy*H*A*B*L**2*m*m').replace('16*xx*yy*H**2*A*B','16*xx*yy*H**2*A*B*L**2*m*m')
    exec(src,env);exec(inspect.getsource(test),env)
    out=env['test'](saved());data={}
    for k,(p,q) in out.items():
        data[k]=dict(numerator=str(p),denominator=str(q))
        log(k,len(p),len(q))
    (root/'results/v11angwall.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':weighted()
