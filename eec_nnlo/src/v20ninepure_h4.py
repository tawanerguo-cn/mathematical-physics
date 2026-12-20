"""Private single-colour H4 checkpoints for sensitive side angles."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20ninepure import WORK,DST,ROOT,get,stage,name,np,sys,time
import v20pureH4 as source
import v20vvrest_fast
import v20virt_pedge as pedge
import shutil
source.cache=WORK/'h4_single'
SCALAR=WORK/'h4_scalar'
def prepare():
    SCALAR.mkdir(exist_ok=True,parents=True)
    shared=ROOT/'build/v20vvrest'
    for patt in ('blocks_*.npz','?_*.dll'):
        for f in shared.glob(patt):
            q=SCALAR/f.name
            if not q.exists():shutil.copyfile(f,q)
    v20vvrest_fast.folder=SCALAR
def h4cell(z,n,m,i,ex):
    def compute():
        prepare()
        r=source.cell(z,i,n,m,ex)
        base=float(pedge.edge(z,i,n,m,ex)[:,0].sum())
        value=r['value']-base
        print(z,i,n,m,'bulk',value,'points',r['total'],'quad',r['quad'],'audit',r['audit'],flush=True)
        return dict(part=i,n=n,m=m,ex=ex,bulk=value,raw=r,base=base)
    return stage(z,f'h4bulk_{n}_{m}_{i}',compute)
def highface(z):
    def f():
        E=pedge.edgesum(z,44,24,(1.8,1.2,3.6),True)[:,0]
        return dict(edges=E.tolist())
    return stage(z,'f4_44_24',f)
def mapped(z,n,m,i,mode,ex):
    from v20ninepair_grid import grid,box
    def compute():
        prepare()
        arr,w=grid(z,i,n,m,ex,mode)
        S,W,ct=box(z,i,*arr)
        L=source.risk(S)
        a,b,_,_=np.indices(L.shape)
        q=L<2.e-10
        if i in (0,1,4):q|=(a==0)&(b==0)
        med=(L<2.e-5)&~q
        lo=~(q|med)
        raw=np.empty_like(W)
        for k,select in [('e',lo),('m',med),('q',q)]:
            if np.any(select):raw[select]=source.one_color(k)(S[select])
        v=w*(W*raw+ct[...,0])
        bound=12000./(4*z*(1-z)*n**3)
        more=((abs(v.sum(-1))[...,None]>bound)|~np.isfinite(v))&~q
        if np.any(more):
            raw[more]=source.one_color('q')(S[more])
            v=w*(W*raw+ct[...,0])
        check=[]
        for sel in (lo,med):
            ids=np.flatnonzero(sel&~more)
            if not len(ids):continue
            rng=np.random.default_rng(791211+i)
            ids=np.unique(np.r_[ids[np.argsort(L.ravel()[ids])[:20]],
                        ids[np.argsort(-abs(v.ravel()[ids]))[:15]],rng.choice(ids,14)])
            pos=np.unravel_index(ids,v.shape)
            delta=(w[pos]*W[pos])*(source.one_color('q')(S[pos])-raw[pos])
            v[pos]+=delta
            check.append(dict(count=len(delta),sumabs=float(abs(delta).sum())))
        assert np.isfinite(v).all()
        val=float(v.sum())
        print(z,i,n,m,mode,'bulk',val,'count',v.size,'quad',q.sum()+more.sum(),'audit',check,flush=True)
        return dict(part=i,n=n,m=m,ex=ex,mode=mode,bulk=val,points=v.size,quad=int(q.sum()+more.sum()),checks=check)
    return stage(z,f'map{mode}bulk_{n}_{m}_{i}',compute)
def extended(z,n,m,parts,mode=4):
    ex=(1.12,1.03,1.)if mode else(1.14,1.02,1.64)
    base=get('v20nine_pair.json')['h4'][str(z)]
    ref=max((t for t in base['grids'].values()if 'bulk'in t),key=lambda t:(t['n'],t['m']))
    old=np.array(ref['bulk'])[:,0]
    g=old.copy()
    q=max(base['faces'].values(),key=lambda a:a['n'])
    pinned=np.array(q['values'])[:,0] if q['n']>=44 else highface(z)['edges']
    prev=base['faces'][str(ref['face_order'])]['values']
    for i in parts:g[i]=(mapped(z,n,m,i,mode,ex)if mode else h4cell(z,n,m,i,ex))['bulk']
    ct=np.array(base['ct'])[:,0].sum()
    h4=float(sum(g)+sum(pinned)-ct)
    print('H4 single colour',z,n,m,parts,h4,'delta',g-old,'face',pinned-np.array(prev)[:,0],flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,n,m,ids,*flags=arg.split(',')
        extended(float(z),int(n),int(m),tuple(range(6))if ids=='all'else tuple(map(int,ids.split('-'))),*map(int,flags))
