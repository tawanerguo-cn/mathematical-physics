"""Collect raw fixed-z and direct moment runs. Defaults consume logs from v5d4_scan."""
from v5d4_scan import work,ROOT,points,req
from v5d4_ct import project
import numpy as np
import subprocess,json,sys
result=ROOT/'results/v5d4.json'

def moment(n,az,order=-2,fast=False):
    return list(map(float,subprocess.check_output([work/'moment',str(n),str(az),str(order),'0','.5',str(int(fast))]).split()))
def direct():
    table=[]
    for n in [4,6,8,10,12,14,16,18]:
        table.append([n,n,-2,*moment(n,n)])
        print(table[-1],flush=True)
        (work/'full.json').write_text(json.dumps(table))
    table=[]
    for n,az,d in [(12,12,-2),(12,24,-2),(18,18,-2),(18,18,-3),(24,16,-2),(24,16,-3),(28,16,-2),(32,16,-2)]:
        table.append([n,az,d,moment(n,az,d,True)[0]])
        print(table[-1],flush=True)
        (work/'fast.json').write_text(json.dumps(table))

def save():
    obj=dict(label='D4, open dz, mu=Q, a^3 times (Nc-1/Nc)*Nc*nf, sigma0',
      rows=['gluon tree with log, SD counterterms','corrected LNF plus distinct four-quark, E terms + D31hat'],
      columns=['rho^-3','rho^-2','rho^-1','finite'],
      evaluation='Mellin finite part. Long double. Default delta=.002, tiny=1e-15. Tensor Gauss differences are diagnostics, not error bounds.',
      points={})
    scans=[(10,'odd'),(12,'even')]
    for z in points:
        out=obj['points'][z]={}
        ct=project(float(z),640)
        out['CT']=ct.tolist()
        out['CT_640_minus_320']=(ct-project(float(z),320)).tolist()
        for n,name in scans:
            key='n'+str(n)
            file=work/(name+'.json')
            if not file.exists():continue
            tab=json.loads(file.read_text())
            if key not in tab.get(z,{}):continue
            raw=np.array(tab[z][key])
            q=raw-ct
            out[key]=dict(R=raw.tolist(),R_minus_CT=q.tolist(),D4=q[:,3].sum())
        if 'n12' in out:out['n12_minus_n10']=out['n12']['D4']-out['n10']['D4']
    obj['moment']=dict(test='2z(1-z)',columns=['n','n_phi','grid','gluon tree','remaining','sum'],fast_columns=['n','n_phi','grid','gluon tree'])
    for name in ['full','fast','alternate']:

        f=work/(name+'.json')
        if f.exists():obj['moment'][name]=json.loads(f.read_text())
    if (work/'extension.json').exists():
        obj['extension']={}
        for z,t in json.loads((work/'extension.json').read_text()).items():
            out=obj['extension'][z]={}
            for key,(r,s) in t.items():
                v=np.array([r,s]);q=v-np.array(obj['points'][z]['CT'])
                out[key]=dict(R=v.tolist(),R_minus_CT=q.tolist(),D4=q[:,3].sum())
    if (work/'delta.json').exists():obj['delta_check']=json.loads((work/'delta.json').read_text())
    result.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')

def checkdelta():
    out={}
    for delta in (.001,.002,.004):
        out[str(delta)]=req('.5',8,1,-2,delta)
    (work/'delta.json').write_text(json.dumps({'z':'.5','n':8,'R_B':out}))

if __name__=='__main__':
    if 'direct' in sys.argv:direct()
    if 'extra' in sys.argv:
        v=[req('.99',14,i) for i in [0,1]]
        t={'.99':{'A14_B14':v,'A18_B14':[req('.99',18,0),v[1]]},'.5':{'A12_B14':[req('.5',12,0),req('.5',14,1)]}}
        (work/'extension.json').write_text(json.dumps(t))
        (work/'alternate.json').write_text(json.dumps([[n,n,-3,*moment(n,n,-3)] for n in (12,14)]))
    if 'delta' in sys.argv:checkdelta()
    save()
