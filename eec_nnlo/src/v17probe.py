"""Select one full-dimensional raw or compressed color numerator for global quadrature."""
from v17global import *
import argparse
def prepare(e,color,compressed=False):
    if compressed:
        d=bank()[e]
        rows=[(k,P)for c,k,f,P in parents()if f==e and c==color]
    else:
        d=next(d for d in json.load(open(root/'results/v16all.json'))if tuple(d['masks'])==e)
        table=traces2({e},full=True)[e]
        rows=[(k,C.from_dict(m)*(-1)**k)for (c,k),m in table.items()if c==color]
    if not rows:raise ValueError('No nonzero trace found; this command does not infer a vanishing physical contribution.')
    def sample(x,ratio=2,moment=True):
        return subtracted(d,rows,x,ratio,moment,compressed)
    return d,sample
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('color');p.add_argument('masks',nargs='+',type=int)
    p.add_argument('--compressed',action='store_true')
    p.add_argument('--angle',default=None);p.add_argument('--dps',type=int,default=42)
    p.add_argument('--shift',type=int,default=2)
    arg=p.parse_args()
    mp.dps=arg.dps
    z=mp.mpf(arg.angle)if arg.angle else None
    assert z is None or 0<z<1
    e=tuple(sorted(arg.masks));d,sample=prepare(e,arg.color,arg.compressed)
    X=[mp.mpf(2*i+2)/(2*i+5)for i in range(len(set(e))+2)]
    f=sample(X,arg.shift,z is None)
    P=moment_plan(d,arg.compressed) if z is None else plan(d)
    k=sum(l==0 for w,l,s in P)
    print('Local dlog integrand only, b=-epsilon; NOT a physical observable. Powers',-k,'through 0',flush=True)
    for n,r in [(18,'.017'),(28,'.01')]:
        print(n,r,mp.nstr(contour(lambda b:f(b,z),n,r,k),20),flush=True)
