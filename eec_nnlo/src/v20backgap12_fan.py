"""Toric valuations of the double inner gap after the transverse Gaussian."""
from v20backgap12_gauss import *
from v20dd import fast_rays
from v20sector import Pull
from v16geom import supp
from v20rfseven_guard import install
import numpy as np
def groups(h,rows):
    basis=h.basis(rows)
    if not basis:return
    floor=min(o[2]for o in basis)
    tab=defaultdict(lambda:h.r.constant(0))
    for c,R,u,v,w,z in basis:
        q=z*prod(a-2*h.b for a in range(floor,u))*prod(a+3*h.b for a in range(1-R,v))
        wb=[]
        for i,g in enumerate(w):
            if not i:wb.append(0)
            elif i in (1,3):wb.append(-g)
            else:
                if g>0:q*=h.B[i]**g
                wb.append(max(0,-g))
        tab[c,u,v,tuple(wb)]+=q
    tab={key:q for key,q in tab.items()if q}
    if not tab:return
    return floor,tab

class Geo:
    def __init__(self,h,tab):
        self.h=h
        P=[h.U,h.V]+h.B
        use=[h.U,h.V]+[q for i,q in enumerate(h.B) if len(q)>1 and any(a[i]>0 for c,u,v,a in tab)]
        self.V=V=fast_rays(use,mode=3)
        self.mesh=Pull(V,use)
        self.d=dt=np.array([(V@np.array(supp(f)).T).min(1)for f in P]).T
        self.slp=V[:,:2].sum(1)+2*dt[:,0]-3*dt[:,1]
        self.energy=V[:,:2].sum(1)
        self.tab=tab
        self.static=(self.slp==0)&(V[:,:2]==0).all(1)
        self.units=P
    def bounds(self):
        V=self.V
        self.low=999+V[:,0]*0
        self.val={}

        self.support=[]
        for key,p in self.tab.items():
            c,u,v,w=key
            shift=self.energy-self.d@np.array((u,v,*w))
            self.val[key]=shift
            A=np.array([list(map(int,m))for m,v in p.terms()],dtype=np.int64)
            self.low=np.minimum(self.low,(V@A[:,:-1].T).min(1)+shift)
            self.support.append((A,shift))
        self.pure=(self.slp==0)&~self.static
        self.danger=np.flatnonzero((self.low<=0)&self.static)
        self.cones=M=self.mesh.matrix()
        self.kt=(self.low[M]<=0).sum(1)
        return self
    def stats(self):
        return [len(self.V),len(self.cones),int(self.low.min()),int(self.kt.max()),int(len(self.danger)),int(np.sum(self.low<0)),
             int(np.sum(self.low<=0)),int(self.pure.sum()),len(self.tab),sum(len(v)for v in self.tab.values())]
def audit(k,keep=None):
    d=families(k)
    start=time.monotonic()
    out={}
    for fs,rows in sorted(d.items(),key=lambda z:(len(z[0]),z[0])):
        if len(fs)<3 or keep and tag(fs)not in keep:continue
        h=H(fs);r=groups(h,rows)
        if not r:continue
        floor,tab=r
        g=Geo(h,tab).bounds()
        a=g.stats();out[tag(fs)]=a
        print(tag(fs),floor,*a,round(time.monotonic()-start,1),flush=True)
    if not keep:(results/f'v20backgap12_fan_{k}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    install(880)
    audit(int(sys.argv[1]),sys.argv[2:])
