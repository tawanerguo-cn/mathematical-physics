"""Additional high-order check of the central angle, reporting all six channels."""
from v20vvbulk_run import evaluate,read,root
import numpy as np
import json,time
def run(z='0.5'):
    tri=read('v20vvbulk_tri_angles')['points'][z]
    single=read('v20vvbulk_angles')['points'][z]
    config=(17,2,.25,14,2e-11)
    start=time.time()
    top=evaluate(z,*config,triangle=True)
    ref=np.array(tri['high'])
    old=np.array(tri['low'])
    base=np.array(single['high'])
    out=dict(z=z,triangle_config=config,seconds=time.time()-start,high=top.tolist(),
             first_shift=(ref-old).tolist(),last_shift=(top-ref).tolist(),
             connected_641=(top+base).tolist(),
             last_scaled_shift=abs((top-ref)/(1+abs(top))).tolist())
    print(z,out['seconds'],top[:,-1],top[:,-1]-ref[:,-1],flush=True)
    return out
if __name__=='__main__':
    import sys
    for z in sys.argv[1:] or ['0.5','0.75']:
        name='v20vvbulk_refine'+('' if z=='0.5' else '_'+str(z).replace('.',''))+'.json'
        (root/'results'/name).write_text(json.dumps(run(z),indent=2)+'\n',encoding='utf-8')
