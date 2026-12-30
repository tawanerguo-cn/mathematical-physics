"""Higher-order midpoint diagnostic for the last FFf box term."""
from v20vvbulk_box_run import *
if __name__=='__main__':
    z='0.5'
    t=time.time()
    current=box(z,4,9)
    old=json.loads((root/'results/v20vvbulk_box_angles.json').read_text(encoding='utf-8'))['points'][z]
    out=dict(z=z,configs=[[3,8],[4,9]],split=.2,pin=1.e-6,seconds=time.time()-t,
             details=point(z,np.array(old['box_high']),current))
    (root/'results/v20vvbulk_box_refine.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(current,out['details']['box_change'])
