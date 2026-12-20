"""Independent checks and selective refinement of the .99 virtual cells."""
from v20ninepair_base import *
if __name__=='__main__':single()
from v20ninepair_grid import grid,box,risk,guarded
from v20virt_grid import run as direct
from v20vvrest_fast import kernel
from v20rfseven_guard import usage
import numpy as np
from hashlib import sha256

OUT=ROOT/'results/v20ninepair_pgrid.json'
CHECKPOINT=OUT.with_suffix('.running.json')
Z=.99
EX=(1.12,1.03,1.)
PARTS=(2,3,4)
BASE='10_7'

def write(d,done):
    t=OUT.with_suffix('.partial')
    t.write_text(json.dumps(d,indent=1,allow_nan=False)+'\n',encoding='utf8')
    t.replace(CHECKPOINT)
    if done:CHECKPOINT.replace(OUT)

def external(n,m,j):
    """Compare sparse rational table and unsimplified hard functions at identical points."""
    a,w=grid(Z,j,n,m,EX,4)
    s,h,ct=box(Z,j,*a)
    score=risk(s)
    # Include both difficult and ordinary points. The log of each invariant
    # is a relative condition indicator near a soft or collinear boundary.
    ix=np.unravel_index(np.unique(np.r_[np.argsort(score.ravel())[:3],
        np.argsort(-np.max(abs(ct*w[...,None]),axis=-1).ravel())[:3],
        np.random.default_rng(560432+j).choice(w.size,5)]),score.shape)
    S=s[ix]
    old=direct(S,quad=True)
    ref=kernel(quad=True)(S)
    dif=ref-old
    err=abs((h[ix]*w[ix])[:,None]*dif)
    return dict(count=len(err),indices=np.array(ix).T.tolist(),
        smallest=float(score[ix].min()),raw_max_rel=np.max(abs(dif)/(1+abs(old)),axis=0).tolist(),
        weighted_l1=err.sum(0).tolist())

def assemble(d,h):
    base=h['grids'][BASE]
    levels=[]
    bulk=np.array(base['bulk'])
    f=np.array(h['faces'][str(base['face_order'])]['values'])
    ct=np.array(h['ct']).sum(0)
    weights=np.array([16/3,12])
    for g in sorted(d['grids'].values(),key=lambda t:(t['n'],t['m'])):
        if len(g['rows'])!=len(PARTS):continue
        prev=bulk.copy()
        for r,j in zip(g['rows'],PARTS,strict=True):
            if r['part']!=j:raise ValueError('wrong cell')
            bulk[j]=r['cell']
        dif=bulk-prev
        delta=dif[:,1:3]@weights
        value=(bulk+f).sum(0)-ct
        g.update(H4=value.tolist(),bulk=bulk.tolist(),last_delta=dif.sum(0).tolist(),
             last_cell_l1=abs(dif).sum(0).tolist(),pair_NS_delta_by_sector=delta.tolist(),
             pair_NS_delta=float(delta.sum()),pair_NS_l1=float(abs(delta).sum()),
             pair_NS_l1_uncombined=float(abs(dif[:,1:3]).sum(0)@weights),
             pair_NS_change_from_base=float((value[1:3]-h['H4'][1:3])@weights),
             Fff_minus_reference=float(value[5]-d['Fff_reference']))
        levels.append(g)
    if levels:
        best=levels[-1]
        d.update(best=[best['n'],best['m']],H4=best['H4'],
           pair_NS_change_from_base=best['pair_NS_change_from_base'],
           last_cell_l1=best['last_cell_l1'],last_delta=best['last_delta'])

def run(levels):
    z=Z
    key=angle(z)
    h=read()['h4'][key]
    assert h['best']==[10,7] and h['grids'][BASE]['map']==4 and tuple(h['grids'][BASE]['ex'])==EX
    stamp=sha256(PATH.read_bytes()).hexdigest()
    saved=CHECKPOINT if CHECKPOINT.exists()else OUT
    d=json.loads(saved.read_text(encoding='utf8'))if saved.exists()else dict(
        scope='Map 4. Supersede only sectors 2,3,4 of the .99 bulk at common face order. Changes are quadrature diagnostics.',
        z=z,colors=COLORS,base_file=PATH.name,base_sha256=stamp,base_order=h['best'],base_H4=h['H4'],
        convention='Same coordinates, matrix elements and subtraction as v20nine_pair. Spot checks use v20virt_grid.run at quadruple precision.',
        parts=PARTS,map=4,ex=EX,face_order=h['grids'][BASE]['face_order'],face_change_sum=h['face_change_sum'],
        Fff_reference=h['H4'][5]-h['Fff_minus_reference'],grids={})
    assert d['base_sha256']==stamp and tuple(d['parts'])==PARTS and tuple(d['ex'])==EX and d['map']==4
    begin=time.perf_counter()
    for n,m in levels:
        row=d['grids'].setdefault(f'{n}_{m}',dict(n=n,m=m,rows=[]))
        assert row['n']==n and row['m']==m
        for j in PARTS[len(row['rows']):]:
            a=external(n,m,j)
            print('direct',n,m,j,a['count'],'L1',max(a['weighted_l1']),flush=True)
            s=guarded(z,j,n,m,EX,mode=4)
            s['direct_probe']=a
            f=ROOT/'results'/f'v20ninepure_0.99_map4bulk_{n}_{m}_{j}.json'
            if f.exists():
                raw=f.read_bytes();q=json.loads(raw)
                assert (q['z'],q['part'],q['n'],q['m'],tuple(q['ex']),q['mode'])==(z,j,n,m,EX,4)
                s['independent_fff']=dict(file=f.name,sha256=sha256(raw).hexdigest(),diff=s['cell'][0]-q['bulk'])
            row['rows'].append(s)
            assemble(d,h)
            write(d,len(row['rows'])==len(PARTS))
            change=np.array(s['cell'])-h['grids'][BASE]['bulk'][j]
            print(n,m,j,'elapsed',round(time.perf_counter()-begin,1),'change',change.round(4),
                 'audit max',max((max(p['sumabs'])for p in s['audit']),default=0),
                 'FFF delta',s.get('independent_fff',{}).get('diff'),usage(),flush=True)
        print(n,m,'H4',np.round(row['H4'],4),'pair NS',row['pair_NS_change_from_base'],
               'last',row['pair_NS_delta'],'L1',row['pair_NS_l1_uncombined'],flush=True)
    return d

if __name__=='__main__':
    import sys
    levels=[tuple(map(int,k.split(',')))for k in sys.argv[1:]]
    run(levels or [(10,10),(12,12)])
