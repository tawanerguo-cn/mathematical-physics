import v6angle as v, os, numpy as np,json,time
from pathlib import Path
def choose(mode):
    v.mode=mode
def call(c,h,s,p=12,a=.0001,mode='full'):
    choose(mode);return np.array(v.batch((p,c,h,s,a))['avg'])
def compute(n=4):
    vals={}
    for c in (1e-4,1e-5):
        a=[]
        for i in range(n):
            r=call(c,5e-5,67570+i)
            q=call(c,2.5e-5,67570+i)
            a.append((r,q))
        x,y=np.asarray(a).transpose(1,0,2)
        d=np.abs(x-y)
        vals[str(c)]={'n':n,'p':12,'peak_z_scaled':(d[:,18:27]*(v.zs*(1-v.zs))).max(0).tolist(),
         'mean_change':(y-x).mean(0).tolist(),'delta_1':float((d[:,18:27]*(v.zs*(1-v.zs))).max()),
         'delta_2':float((d[:,36:45]*(v.zs*(1-v.zs))).max())}
        print(c,vals[str(c)]['delta_1'],vals[str(c)]['delta_2'],flush=True)
    x=call(1e-4,5e-5,66303,p=15,mode='full')
    y=np.array(v.read('data/v6angle_c4.jsonl')[2]['avg'])
    z=np.array(v.read('data/v6angle_add4.jsonl')[2]['avg'])
    vals['split']={'peak':float(abs(x-y-z)[:54].max()),'nextra':int(round(32768*z[54]))}
    print(vals['split'],flush=True)
    y=call(1e-5,5e-5,66303,p=15,mode='primary')
    x=np.array(v.read('data/v6angle_c5.jsonl')[2]['avg'])
    z=np.array(v.read('data/v6angle_add5.jsonl')[2]['avg'])
    vals['split5']={'peak':float(abs(x-y-z)[:54].max()),'nextra':int(round(32768*z[54]))}
    print(vals['split5'],flush=True)
    (v.base/'results/v6accuracy.json').write_text(json.dumps(vals,indent=2)+'\n')
if __name__=='__main__':compute()
