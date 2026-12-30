"""Three-flavour map-4 control calculations. Reuse the full-colour continuum faces."""
from v20ninepair_base import *
if __name__=='__main__':single()
from v20ninepair_grid import grid,box,risk
from v20virt_faf import engine
from v20rfseven_guard import usage
import numpy as np

OUT=ROOT/'results/v20ninepair_fgrid.json'
def write(d):
    t=OUT.with_suffix('.partial')
    t.write_text(json.dumps(d,indent=1,allow_nan=False)+'\n',encoding='utf8')
    t.replace(OUT)

def sector(z,j,n,m,ex):
    x,w=grid(z,j,n,m,ex,4)
    S,W,ct=box(z,j,*x)
    L=risk(S)
    u=engine(False)(S)[...,3:]
    v=w[...,None]*(W[...,None]*u+ct[...,3:])
    peak=np.linalg.norm(v.sum(axis=-2),ord=np.inf,axis=-1)
    bad=(~np.isfinite(peak))|(peak>20000/(4*z*(1-z)*n**3))
    full=engine(True)
    force=(L<1.e-13)|bad[...,None]
    if np.any(force):
        u[force]=full(S[force])[...,3:]
        v=w[...,None]*(W[...,None]*u+ct[...,3:])
    if not np.isfinite(v).all():raise ArithmeticError(('nonfinite',z,j))
    inv=np.flatnonzero(~force)
    rng=np.random.default_rng(242911+j)
    e=np.max(abs(v),axis=-1)
    ii=np.unique(np.r_[inv[np.argsort(L.ravel()[inv])[:24]],inv[np.argsort(-e.ravel()[inv])[:16]],rng.choice(inv,20)])
    idx=np.unravel_index(ii,L.shape)
    diff=(w[idx]*W[idx])[:,None]*(full(S[idx])[...,3:]-u[idx])
    v[idx]+=diff
    if not np.isfinite(v).all():raise ArithmeticError(('nonfinite audit',z,j))
    return dict(part=j,bulk=v.sum(axis=(0,1,2,3)).tolist(),nodes=int(L.size),quad=int(force.sum()),
       peak=np.max(abs(v.sum(axis=-2)),axis=(0,1,2)).tolist(),checked=len(ii),audit_l1=abs(diff).sum(0).tolist())

def run(z,levels=((10,7),(12,9),(15,11),(18,13)),p=1.):
    h=read()['h4'][angle(z)]
    d=json.loads(OUT.read_text(encoding='utf8'))if OUT.exists()else dict(
         colors=COLORS[3:],scope='Bulk-only map 4, independent three-flavour loop, H4. Same analytic finite surfaces and inserted GPL as v20nine_pair.',points={})
    t=d['points'].setdefault(angle(z),dict(z=z,grids={}))
    n0,m0=h['best'];base=h['grids'][f'{n0}_{m0}']
    c=np.array(h['ct'])[:,3:].sum(0)
    f=np.array(h['faces'][str(base['face_order'])]['values'])[:,3:]
    ref=h['H4'][5]-h['Fff_minus_reference']
    start=time.perf_counter()
    t.update(base_order=h['best'],base_H4=h['H4'][3:],Fff_reference=ref,face_order=base['face_order'],
             face_change=h['face_change_sum'][3:],explanation='Variations and selected precision changes are not rigorous bounds.')
    ex=(1.12,1.03,p)
    for n,m in levels:
        tag=f'{n}_{m}_{p}'
        row=t['grids'].setdefault(tag,dict(n=n,m=m,ex=ex,rows=[]))
        assert list(row['ex'])==list(ex)
        for j in range(len(row['rows']),6):
            a=sector(z,j,n,m,ex)
            row['rows'].append(a)
            print(z,n,m,j,'quad',a['quad'],'audit',max(a['audit_l1']),round(time.perf_counter()-start,1),usage(),flush=True)
            write(d)
        B=np.array([a['bulk']for a in row['rows']])
        value=(B+f).sum(0)-c
        row.update(H4=value.tolist(),Fff_minus_reference=float(value[2]-ref),
            diff_vs_six_color=(B-np.array(base['bulk'])[:,3:]).sum(0).tolist(),
            l1_vs_six_color=abs(B-np.array(base['bulk'])[:,3:]).sum(0).tolist(),
            audit_l1=np.array([a['audit_l1']for a in row['rows']]).sum(0).tolist())
        ready=sorted((q for q in t['grids'].values()if 'H4'in q),key=lambda q:(q['n'],q['m']))
        r=ready[-1]
        t.update(H4=r['H4'],best=[r['n'],r['m']],Fff_minus_reference=r['Fff_minus_reference'])
        if len(ready)>1:
            change=np.array([a['bulk']for a in r['rows']])-np.array([a['bulk']for a in ready[-2]['rows']])
            t.update(last_delta=change.sum(0).tolist(),last_cell_change_sum=abs(change).sum(0).tolist())
        write(d)
        print(z,n,m,np.round(value,6),'Fff error',row['Fff_minus_reference'],'last L1',t.get('last_cell_change_sum'),flush=True)
    return t
if __name__=='__main__':
    import sys
    z=float(sys.argv[1])
    levels=[tuple(map(int,k.split(',')))for k in sys.argv[2:]]
    if levels:run(z,levels)
    else:run(z)
