"""Power-counted moments, directional Chebyshev tails, and tiled high-order replay."""
from v20cmab_run import *
from v20cmab_orders import info
def compute(k,j,n,sc=1.0,dep=6,cut=0,pow=1,batch=140000):
    z=charts(k)[j]
    h=info(k,z)
    assert all(min(v)>=-1 for v in h),(k,j,h)
    nn=tuple(map(int,np.broadcast_to(n,(4,))))
    tiles=[None]
    if prod(nn)>batch:
        i=int(np.argmax(nn))
        nr=int(np.ceil(prod(nn)/batch))
        tiles=[(i,tab)for tab in np.array_split(np.arange(nn[i]),nr)]
    s=0
    for tile in tiles:
        G=Grid(z,nn,sc,pow,tile)
        G.integer_orders=h
        if cut:G.filter=cut
        w=np.asarray(primary(G,dep)if k=='P'else mixed(G,k,dep))
        assert np.isfinite(w).all()
        s=s+w
    v=s[:,0]if cut else s
    errors=np.max(abs(s[:,1:]),axis=(0,2))if cut else None
    return dict(id=j,k=k,n=nn,scale=sc,power=pow,dep=dep,cut=cut,h=h,
                data=v.tolist(),sensitivity=errors.tolist()if cut else None)
def delta(k,n1='17_scaled',n2='22_fine'):
    from v20cmab_sum import part
    name='gluon'if k=='g'else k
    return np.max(abs(part(name,n1)-part(name,n2)),axis=(1,2))
def calc(k,ids,profile,redo=False):
    label='gluon'if k=='g'else k
    path=ROOT/'results'/('v20cmab_refine_'+label+'_'+profile+'.json')
    def read(p):return json.loads(p.read_text(encoding='utf8'))if p.exists()else {}
    src=read(path)
    st=perf_counter()
    if profile not in ('rank','probe'):
        baseline=read(path.with_name(path.name.replace('_'+profile+'.json','_rank.json')))
    for i in ids:
        j=int(i)
        if not redo and str(j)in src:continue
        if profile=='rank':n,sc,dep,cut=16,1.12,5,3
        elif profile=='probe':n,sc,dep,cut=21,1.2,6,3
        else:
            delta0=np.array(baseline[str(j)]['sensitivity'])
            n=np.clip(np.ceil(17+2.1*np.log10(np.maximum(delta0,2e-10)/2.e-8)),14,34).astype(int)
            if profile in ('focus','focus2','focus3'):
                # Raise just the axes on which removing three Chebyshev modes
                # changed a projected Laurent coefficient.
                n=np.clip(np.ceil(16+3.5*np.log10(np.maximum(delta0,2e-10)/1.e-9)),15,47).astype(int)
                if profile=='focus':sc,dep,cut=1.07,5,0
                if profile=='focus2':n,sc,dep,cut=n+3,1.18,6,0
                if profile=='focus3':n,sc,dep,cut=n+5,1.2,7,0
            elif profile=='second':n,sc,dep,cut=n+3,1.04,6,0
            elif profile=='third':n,sc,dep,cut=n+5,1.24,7,0
            else:n,sc,dep,cut=n,1.17,5,0
        r=compute(k,j,n,sc,dep,cut)
        src[str(j)]=r
        path.write_text(json.dumps(src,allow_nan=False,separators=(',',':'))+'\n',encoding='utf8')
        print(k,j,len(src),round(perf_counter()-st,2),n,np.sum(r['data'],axis=0)[-1],r['sensitivity'],flush=True)
if __name__=='__main__':
    guard(905)
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('parts')
    p.add_argument('profile')
    p.add_argument('ids',type=int,nargs='*')
    p.add_argument('--redo',action='store_true')
    p.add_argument('--target',type=float,default=0)
    args=p.parse_args()
    for k in args.parts:
        if args.ids:ids=args.ids
        else:
            ds=delta(k)
            ids=[j for j in np.argsort(-ds)if ds[j]>=args.target]
        calc(k,ids,args.profile,args.redo)


