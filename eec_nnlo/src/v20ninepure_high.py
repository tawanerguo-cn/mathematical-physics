"""Independent high-grid checks of angular support and endpoint scaling."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure_support import *
import v20ninepure as ns
from v20ninepure_summary import realrow
from math import fsum

def warp(z,i,variant):
    # Recoil b=1-z in PP can sit at r,w=O(1-z). Remaining endpoint maps
    # use a moderate geometric compression, never a measured normalization.
    if not variant:return (1,1,1,1)
    if z<.5:
        s=max(z**.5,.08)
        if i in (10,11):return (1,1,s,1)
        if i in (0,1):return (s,1,s,1)
        return (1,1,1,1)
    s=(1-z)**.5
    if i in (2,3,4,5):return (s,1,s,1)
    if i in (6,7,8,9):return (s,1,1,s)
    if i in (10,11):return (s,1,1,1)
    return (1,1,1,1)
def selection(z,kind):
    if z<.5:return (0,1,6,8,10,11)
    if kind=='face':return tuple(range(12))
    return (2,3,4,5,6,7,9,10,11)

def compute(z,n,m,h,kind,variant,scale,rows=None):
    target=selection(z,kind)if rows is None else rows
    result={}
    for i in target:
        w=warp(z,i,variant)
        a=recalc(z,n,m,h,kind,2,scale,(i,),w)
        result[str(i)]=a['rows'][str(i)]
    return result
def build(z,ni,nf,baselevel=2,variant=1,scale=-1,irefine=None,frefine=None):
    base=ns.real(z,ns.LEVELS[baselevel])
    ex=base['settings']
    def calc():
        p=ns.interior(z,*ex[:3]);F=ns.faces(z,*ex[3:6])
        oldp=np.array(p['interior']);oldf=ns.comp.face_totals(F)[:,-1]
        # Replace selected components by separately integrated, not fitted, values.
        cp=p.copy();cp['interior']=p['interior'].copy()
        cf=F.copy();cf['faces']=F['faces'].copy()
        subs={}
        if nf:
            q=compute(z,*nf,'face',variant,scale,frefine)
            cf['faces'].update(q)
            subs['face']=sorted(map(int,q))
        if ni:
            q=compute(z,*ni,'in',variant,scale,irefine)
            for j,y in q.items():cp['interior'][int(j)]=float(y)
            subs['in']=sorted(map(int,q))
        add=ns.comp.face_totals(cf)[:,-1]
        g=base['real']['GG'][1:]
        d=ns.comp.combine(z,cp,cf,g,np.array(base['gf']))
        d.update(settings=ex,interior=cp['interior'],endpoints=add.tolist(),gf=base['gf'],
                 gg_se=base['gg_se'],gg_soft=base['gg_soft'],lattice_error=base['lattice_error'],
                 replaced=subs,angular_faces=nf,angular_interior=ni,warp=variant,scale=scale,
                 deltas=dict(faces=(add-oldf).tolist(),interior=(np.array(cp['interior'])-oldp).tolist()))
        print('combined',z,ni,nf,d['H5_no_exchange'],flush=True)
        return d
    def part(n):return '-'.join(map(str,n))if n else 'base'
    tag=f'alt_{baselevel}_{variant}_{scale}_{part(ni)}_{part(nf)}'
    if irefine is not None:tag+='_i'+part(irefine)
    if frefine is not None:tag+='_f'+part(frefine)
    return stage(z,tag,calc)
def parse(tok):
    if tok=='none':return None
    return tuple(map(int,tok.split(',')))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,ni,nf,v,s,*rows=arg.split(':')
        r=build(float(z),parse(ni),parse(nf),2,int(v),int(s),*map(parse,rows))
        print(realrow(r),flush=True)
