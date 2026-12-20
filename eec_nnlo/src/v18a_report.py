"""Replica errors joint across cuts, independent between D and AB."""
from pathlib import Path
import numpy as np,json
root=Path(__file__).resolve().parents[1]/'results'
def obj_rv():return json.loads((root/"v7rv.json").read_text())["replicas"]
def report(save=True):
    obj=lambda s:json.loads((root/('v18a'+s+'.json')).read_text())
    A=obj('_repair');D=obj('_d')
    assert A['cuts']==D['cuts']
    a=np.array(A['values'])[:,:,6:].transpose(2,0,1)
    d=120*np.array(D['values'])
    def stat(x):
        return np.stack([x.mean(0),x.std(0,ddof=1)/np.sqrt(len(x))],axis=-1)
    def comb(x,y):
        x=stat(x);y=stat(y)
        return np.column_stack((x[:,0]+y[:,0],np.hypot(x[:,1],y[:,1])))
    res={'cuts':A['cuts'],'Cpar':{k:stat(x).tolist()for k,x in zip(('Rs_plus_P','Ws_minus_P','AB','D'),[*a,d])}}
    for k,x in zip(('remainder_D','ABD'),[a[0],a[2]]):
        res['Cpar'][k]=comb(x,d).tolist()
        res['Cpar'][k+'_shell']=comb(-np.diff(x),-np.diff(d)).tolist()
    for k,x in res['Cpar'].items():print(k,np.round(x,2).tolist())
    # No naked A5 average or delta_A5 enters this baseline.
    from v6join import get,weights
    w=3*weights(3,5,(2,-1,-1,2,-1))
    a=get("v6ab")[0]; d=get("v5moments")[0]
    assert a["obs"]=="I0" and float(a["cut"])==1e-6 and d["j"]=="0"
    sh=next(row for row in get("v7rv_shell") if row["shell"]=="8_to_6" and row["obs"]=="I0")
    u,v=np.mean([[z["d"][0],z["a"][0]]for z in obj_rv()],axis=0)
    def item(label,key):
        row=next(x for x in get(label)if x.get("obs",x.get("z"))=="I0")
        return float(row[key])
    z=[float(a["A3"])+float(a["A4"])+float(sh["A4"])+(2*u-v)/8,
       float(a["B3"])+float(a["B4"])-v/4,item('v6c','C_ant'),
       float(d["D3"])+float(d["D4"]),item('v6ff','FFf'),item('v6nf2','Fff'),item('v6sing','S')]
    reference=3525.
    base=w@z
    res['mixed_only']=dict(held_v7_without_ABD5=base,held_columns=z,reference=reference,
                           offsets=(base+np.array(res['Cpar']['ABD'])[:,0]-reference).tolist())
    print(res['mixed_only'])
    if save:(root/'v18a_summary.json').write_text(json.dumps(res)+'\n')
    return res
if __name__=='__main__':report()
