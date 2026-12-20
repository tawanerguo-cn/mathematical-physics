"""Coverage away from the central sample, including the two narrow angles."""
from v20srr import *
import math
def run():
    old=json.loads((ROOT/'results/v20sing_nine.json').read_text(encoding='utf-8'))
    rows=[]
    for z,v in old['points'].items():
        ref=v['five']
        y=estimate(z,m=14,n=32,rep=4)
        gap=y['mean']['total']-ref['total']
        shift=gap/math.hypot(y['se']['total'],ref['se'])
        rows.append(dict(z=z,result=y,reference=ref['total'],reference_se=ref['se'],standardized=shift))
        print(z,y['mean']['total'],y['se']['total'],shift,y['peak'],flush=True)
    (ROOT/'results/v20srr_nine.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()
