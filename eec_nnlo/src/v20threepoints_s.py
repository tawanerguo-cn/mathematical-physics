"""Fill the missing singlet angle with the same finite cuts and RR controls as 3/4."""
import json
from pathlib import Path
from v20sing_total import nonreal,from_estimate,RESULT
import v20srr
def run():
    file=RESULT/'v20threepoints_s.json'
    h='0.25'
    x=dict(z=h,normalization='Born dz, S stripped of kappa and a^3')
    if file.exists():x=json.loads(file.read_text(encoding='utf8'))
    def checkpoint():
        file.write_text(json.dumps(x,indent=1,allow_nan=False)+'\n',encoding='utf8')
    for level in (2,3):
        key='nonreal_'+str(level)
        if key not in x:
            x[key]=nonreal(h,level)
            checkpoint()
        print(key,x[key],flush=True)
    for key,m,n,rep,seed in [('low',14,32,4,271803),('high',17,40,8,782915)]:
        if key not in x:
            rr=v20srr.estimate(float(h),m=m,n=n,rep=rep,seed=seed)
            x['RR_'+key]=rr
            x[key]=from_estimate(x['nonreal_3'if key=='high'else'nonreal_2'],rr)
            checkpoint()
        print(key,x[key]['S'],x[key]['rr_sampling_se'],flush=True)
    return x
if __name__=='__main__':run()
