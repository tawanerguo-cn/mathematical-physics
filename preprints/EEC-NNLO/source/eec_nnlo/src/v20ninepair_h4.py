"""Guarded six-colour H4. One durable checkpoint per sector."""
from v20ninepair_base import *
if __name__=='__main__':single()
import numpy as np
from v20virt_pscan import guarded
from v20virt_pedge import edgesum
from v20virt_gpl import evaluate
from v20np5 import read as archive
from v20rfseven_guard import usage

def run(z,n=6,m=4,ex=(1.12,1.03,1.5),mode=None):
    key=angle(z);d=read();start=time.perf_counter()
    h=d['h4'].setdefault(key,dict(z=z,grids={},faces={},colors=COLORS))
    assert float(h['z'])==z
    tag=str(n)+'_'+str(m)
    t=h['grids'].setdefault(tag,dict(n=n,m=m,ex=ex,rows=[]))
    if list(t['ex'])!=list(ex):raise ValueError('grid exponents mismatch')
    if t['rows']and t.get('map')!=mode:raise ValueError('different grid map')
    if mode is not None:
        from v20ninepair_grid import guarded as special
        t.update(map=mode,cell_convention='bulk without any integrated face')
    if 'ct'not in h:
        h['ct']=evaluate(key).tolist()
        save(d)
    orders=[(24,16,(1.6,1.2,3.)),(36,22,(1.7,1.2,3.4))]
    if n>=8:orders.append((44,24,(1.8,1.2,3.6)))
    if n>=10 and not any(v['n']>=56 for v in h['faces'].values()):orders.append((56,30,(1.8,1.2,3.6)))
    for order in orders:
        l,b,e=order
        if str(l)in h['faces']:continue
        mat=edgesum(z,l,b,e,True)
        if not np.isfinite(mat).all():raise ArithmeticError('nonfinite surface terms')
        h['faces'][str(l)]=dict(n=l,m=b,ex=e,values=mat.tolist())
        save(d)
    print(z,'faces & CT',round(time.perf_counter()-start,1),usage(),flush=True)
    for part in range(len(t['rows']),6):
        row=guarded(z,part,n,m,ex)if mode is None else special(z,part,n,m,ex,mode)
        t['rows'].append(row)
        save(d)
        print(z,n,part,'quad',row['quad'],row['repair'],'seconds',round(time.perf_counter()-start,2),
             np.round(row['cell'][:3],4),usage(),flush=True)
    raw=np.array([r['cell']for r in t['rows']])
    aligned=raw-edgesum(z,n,m,ex)if mode is None else raw
    faces=sorted(h['faces'].values(),key=lambda a:a['n'])
    add=np.array(faces[-1]['values'])
    estimate=(aligned+add).sum(axis=0)-np.array(h['ct']).sum(axis=0)
    tref=float(archive('v20hardff_raw')['points'][key]['H4'])
    t.update(H4=estimate.tolist(),bulk=aligned.tolist(),face_order=faces[-1]['n'],
        Fff_minus_reference=float(estimate[5]-tref),seconds_since_resume=time.perf_counter()-start)
    ready=sorted((v for v in h['grids'].values()if 'bulk'in v),key=lambda v:(v['n'],v['m']))
    for g in ready:
        if g['face_order']==faces[-1]['n']:continue
        new=(np.array(g['bulk'])+add).sum(0)-np.array(h['ct']).sum(0)
        g.update(H4=new.tolist(),face_order=faces[-1]['n'],Fff_minus_reference=float(new[5]-tref))
    best=ready[-1]
    h.update(H4=best['H4'],Fff_minus_reference=best['Fff_minus_reference'],best=[best['n'],best['m']],
          face_change_sum=abs(add-np.array(faces[-2]['values'])).sum(0).tolist())
    if len(ready)>=2:
        dif=np.array(best['bulk'])-np.array(ready[-2]['bulk'])
        h.update(last_grid_change=dif.sum(axis=0).tolist(),last_cell_change_sum=abs(dif).sum(axis=0).tolist())
    if key in d['runs']:
        from v20ninepair import summary
        summary(d,z)
    save(d)
    print(z,tag,'H4',np.round(h['H4'],6),'Fff residual',h['Fff_minus_reference'],flush=True)
    return h
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('z',type=float,nargs='+')
    p.add_argument('--n',type=int,default=6)
    p.add_argument('--m',type=int,default=4)
    p.add_argument('--map',type=int,choices=(0,1,2,3,4),default=None,help='integrate only bulk. 0 old nodes, 1 endpoint adapted, 4 symmetric r')
    p.add_argument('--r-power',type=float,default=1.5)
    a=p.parse_args()
    for z in a.z:run(z,a.n,a.m,(1.12,1.03,a.r_power),mode=a.map)
