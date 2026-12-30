"""Bounded-memory side-angle H4 using all six retained colour columns."""
import time,json,sys
import numpy as np
from v20virt_pscan import root,guarded,edgesum,evaluate
def read(stem):
    return json.loads((root/'results'/(stem+'.json')).read_text(encoding='utf8'))
def scan(z,n,m,ex=(1.12,1.03,1.5)):
    path=root/f'results/v20mixH4_{z}_{n}_{m}.json'
    if path.is_file():
        obj=json.loads(path.read_text(encoding='utf8'))
        assert (z,n,m,ex)==(obj['z'],obj['n'],obj['m'],tuple(obj['ex']))
    else:
        obj=dict(z=z,n=n,m=m,ex=ex,colors=['FFF','FFA','FAA','FFf','FAf','Fff'],rows=[])
    def save():
        temp=path.with_suffix('.new')
        temp.write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
        temp.replace(path)
    for i in range(len(obj['rows']),6):
        t=time.perf_counter()
        row=guarded(z,i,n,m,ex)
        row['seconds']=time.perf_counter()-t
        obj['rows'].append(row);save()
        print(z,n,m,i,round(row['seconds'],2),np.array(row['cell'])[:3],flush=True)
    raw=np.array([r['cell']for r in obj['rows']])
    source=f'v20vvrest_mom_{z}_6_4'
    ct=np.array(read(source)['ct']) if (root/f'results/{source}.json').is_file() else evaluate(z)
    faces=read('v20virt_pedge')
    if str(z) in faces:
        q=faces[str(z)]['continuum']
    else:
        q=[{'edges':edgesum(z,r,s,(1.60,1.20,3.),True).tolist()}for r,s in [(24,16),(36,24)]]
    edge=np.array(q[-1]['edges'])
    base=edgesum(z,n,m,ex)
    rows=raw-base+edge
    obj.update(raw=raw.tolist(),ct=ct.tolist(),edge=edge.tolist(),base=base.tolist(),
               cells=rows.tolist(),H4=(rows.sum(0)-ct.sum(0)).tolist(),
               last_face_delta=np.abs(edge-np.array(q[-2]['edges'])).sum(0).tolist())
    save()
    print('H4',z,n,m,obj['H4'],flush=True)
    return obj
if __name__=='__main__':
    for spec in sys.argv[1:]:
        z,n,m=spec.split(',')
        scan(float(z),int(n),int(m))
