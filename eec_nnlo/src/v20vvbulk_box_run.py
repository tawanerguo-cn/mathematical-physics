"""Six unordered detector pairs in the raw FFf color, no four-particle UV."""
from v20vvbulk_box import *
import hashlib

def box(z,n=3,extra=8,split=.2,pin=1.e-6):
    if not(0<float(z)<1 and 2<=n<=30 and 2<=extra<=30 and 0<split<1 and 0<=pin<=.001):
        raise ValueError
    exe=folder/'box112.exe'
    tab=folder/'box112.txt'
    if not exe.exists()or not tab.exists():buildbox()
    raw=subprocess.run([str(exe),str(tab),*map(str,(z,n,split,extra,0,16548,pin))],
                       capture_output=True,text=True,cwd=root,check=True)
    value=np.fromstring(raw.stdout,sep=' ')
    if len(value)!=5 or not np.isfinite(value).all():raise ArithmeticError(raw.stderr)
    return value

def evaluate(z,n=3,extra=8,level=1,bulk_order=14):
    """Raw FFf through b^0, starts at b^-6 with two diagnostic components."""
    from v20vvbulk_join import evaluate as early
    x=early(z,n=bulk_order,level=level)[3].copy()
    x[2:]+=box(z,n,extra)
    return x

def point(z,low,high):
    prior=json.loads((root/'results/v20vvbulk_partial.json').read_text(encoding='utf-8'))['points'][z]['partial_945']
    before=np.array(prior[3])
    total=before.copy();total[2:]+=high
    return dict(previous=before.tolist(),box_low=low.tolist(),box_high=high.tolist(),
                box_change=(high-low).tolist(),FFf_sum=total.tolist(),FAf_same_box=(-high/2).tolist())

def study():
    target=root/'results/v20vvbulk_box_angles.json'
    inputs=[root/'src'/f for f in ('v20vvbulk_box.cpp','v20vvbulk_cube.cpp','v20vvbulk_box.py','v20vvbulk_cube_build.py','v20four.cpp')]
    sig=hashlib.sha256(b''.join(f.read_bytes()for f in [*inputs,rawpath(kind)])).hexdigest()
    results=dict(scope='FFf raw RV complete in graph content, no UV. Finite truncations only, large changes.',
                 box_powers=[-4,-3,-2,-1,0],sum_powers=list(range(-6,1)),configs=[[2,6],[3,8]],
                 split=.2,pin=1.e-6,inputs=sig,points={})
    if target.exists():
        prev=json.loads(target.read_text(encoding='utf-8'))
        if prev.get('inputs')==sig and prev.get('configs')==results['configs']:results=prev
    for z in ('0.25','0.75','0.5'):
        if z in results['points']:continue
        samples=[]
        for args in results['configs']:
            t=time.time();v=box(z,*args)
            print(z,args,round(time.time()-t,1),v,flush=True)
            samples.append(v)
        results['points'][z]=point(z,*samples)
        target.write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':study()
