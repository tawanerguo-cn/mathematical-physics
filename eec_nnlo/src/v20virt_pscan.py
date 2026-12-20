"""Full-colour integration, selected scalar and full quadruple precision."""
from v20virt_full import *
from v20vvrest_fast import kernel
from v20virt_pedge import edgesum
from v20virt_gpl import evaluate

def risk(S):
    E=np.stack([sum(S[...,idx(i,j)]for j in range(4)if i!=j)for i in range(4)],axis=-1)
    D=np.stack([E[...,i]*E[...,j]-S[...,idx(i,j)]for i,j in edges],axis=-1)
    t=np.stack([(1-S[...,i]-S[...,5-i])**2-4*S[...,i]*S[...,5-i]for i in range(3)],axis=-1)
    return np.minimum(np.minimum(S.min(axis=-1),D.min(axis=-1)),t.min(axis=-1))
def guarded(z,part,n,m,ex,quadlim=2.e-10,mixedlim=2.e-5):
    ext=kernel()
    mixed=kernel(mixed=True)
    quad=kernel(quad=True)
    arrays,wt=grids(z,part,n,m,ex)
    S,W,ct=full_box(z,part,*arrays)
    L=risk(S)
    i,j,k,b=np.indices(L.shape)
    severe=(L<quadlim)
    if part in (0,1,4):
        severe|=((i==0)&(j==0))
    medium=(L<mixedlim)&(~severe)
    other=~(severe|medium)
    r=np.empty_like(S)
    for f,ix in [(ext,other),(mixed,medium),(quad,severe)]:
        if np.any(ix):r[ix]=f(S[ix])
    h=wt[...,None]*(r*W[...,None]+ct)
    bad=~np.all(np.isfinite(h),axis=-1)
    top=np.max(abs(np.sum(h,axis=-2)),axis=-1)
    peak=np.unravel_index(np.nanargmax(top),top.shape)
    group=(top>12000./n**3)
    recheck=(bad|group[...,None])&(~severe)
    if np.any(recheck):
        r[recheck]=quad(S[recheck])
        h=wt[...,None]*(r*W[...,None]+ct)
    assert np.isfinite(h).all(),(part,n)
    # At least two sets of independent calculations, biased towards the
    # remaining smallest invariants of both lower-precision classes.
    audit=[]
    rng=np.random.default_rng(9184+part)
    for label,ix in [('extended',other),('mixed',medium)]:
        ids=np.flatnonzero(ix&~recheck)
        if not len(ids):continue
        e=np.max(abs(h),axis=-1).ravel()[ids]
        ids=np.unique(np.r_[ids[np.argsort(L.ravel()[ids])[:15]],ids[np.argsort(-e)[:10]],rng.choice(ids,12)])
        ix=np.unravel_index(ids,L.shape)
        diff=(W[ix]*wt[ix])[:,None]*(quad(S[ix])-r[ix])
        row=dict(label=label,n=len(ids),sumabs=abs(diff).sum(axis=0).tolist(),delta=diff.sum(axis=0).tolist())
        audit.append(row)
        h[ix]+=diff
    result=h.sum(axis=(0,1,2,3))
    return dict(part=part,cell=result.tolist(),n=len(L.ravel()),mixed=int(medium.sum()),quad=int(severe.sum()),repair=int(recheck.sum()),
         peak=np.max(abs(np.sum(h,axis=-2)),axis=(0,1,2)).tolist(),audit=audit)
def scan(n,m,ex,z=.5,reuse=True):
    p=root/'results'
    path=p/f'v20virt_pscan_{n}_{m}.json'
    rows=[]
    if reuse and path.exists():
        data=json.loads(path.read_text(encoding='utf8'))
        assert data['n']==n and data['m']==m and tuple(data['ex'])==ex and data['z']==z
        rows=data['rows']
    d=dict(scope='Born a^3 dz. H4 after all matched subtractions. H4_face uses the same rule with a separately resolved finite face.',
           n=n,m=m,ex=ex,z=z,colors=['FFF','FFA','FAA','FFf','FAf','Fff'],rows=rows)
    for part in range(len(rows),6):
        tic=time.perf_counter()
        row=guarded(z,part,n,m,ex)
        print(part,'time',round(time.perf_counter()-tic,2),'mixed',row['mixed'],'quad',row['quad'],'check',row['repair'],'cell',np.round(row['cell'],6),
            'audit',[round(max(q['sumabs']),7)for q in row['audit']],flush=True)
        rows.append(row)
        path.write_text(json.dumps(d,indent=1,allow_nan=False)+'\n',encoding='utf8')
    cells=np.array([r['cell']for r in rows])
    ct=evaluate(z)
    base=edgesum(z,n,m,ex)
    face=json.loads((p/'v20virt_pedge.json').read_text(encoding='utf8'))[str(z)]['continuum'][-1]
    updated=cells-base+np.array(face['edges'])
    d.update(cells=cells.tolist(),ct=ct.tolist(),H4=(cells.sum(axis=0)-ct.sum(axis=0)).tolist(),cells_face=updated.tolist(),
          H4_face=(updated.sum(axis=0)-ct.sum(axis=0)).tolist(),base=base.tolist(),face=face)
    print(n,m,'original',d['H4'],'face',d['H4_face'],flush=True)
    path.write_text(json.dumps(d,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':
    n,m=map(int,sys.argv[1:3])
    ex=tuple(map(float,sys.argv[3:]))or(1.12,1.03,1.5)
    scan(n,m,ex)
