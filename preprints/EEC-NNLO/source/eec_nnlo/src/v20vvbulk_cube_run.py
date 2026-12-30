"""Three-mass numerical truncations. No UV counterterm, six unordered pairs."""
from v20vvbulk_cube_build import *
import hashlib
def signature():
    paths=[root/'src'/s for s in ('v20vvbulk_cube.cpp','v20vvbulk_cube.py','v20vvbulk_cube_build.py','v20four.cpp')]+[rawpath((2,2))]
    return hashlib.sha256(b''.join(p.read_bytes()for p in paths)).hexdigest()
def ensure():
    exe=folder/'cube22.exe';tab=folder/'cube22.txt';fingerprint=folder/'cube22.sha256'
    key=signature()
    if not exe.exists()or not tab.exists()or not fingerprint.exists()or fingerprint.read_text(encoding='utf-8')!=key:
        build()
        fingerprint.write_text(key,encoding='utf-8')
    return exe,tab
def evaluate(z,n=4,split=.2,extra=8,pin=1.e-6,first=0,last=2352):
    if not(0<float(z)<1 and 2<=n<=45 and 0<=split<1 and 0<=extra<45 and 0<=pin<1.e-3 and 0<=first<=last<=2352):
        raise ValueError
    exe,tab=ensure()
    output=subprocess.run([str(exe),str(tab),*map(str,(z,n,split,extra,first,last,pin))],capture_output=True,text=True,check=True)
    v=np.fromstring(output.stdout,sep=' ').reshape(2,5)
    if not np.isfinite(v).all():raise ArithmeticError(output.stderr)
    return v
def study():
    target=root/'results/v20vvbulk_cube_angles.json'
    results=dict(scope='22 connected bare RV rows with 3-mass triangles only, no UV. Diagnostics with large residual truncation changes.',
                 pairs=132,colors=['FFF','FFA'],b=[-4,-3,-2,-1,0],configs=[[3,.2,6,1e-6],[4,.2,8,1e-6]],points={},source_sha256=signature())
    if target.exists():
        old=json.loads(target.read_text(encoding='utf-8'))
        if old['configs']==results['configs'] and old.get('source_sha256')==signature():results=old
    for z in ('0.5','0.25','0.75'):
        if z in results['points']:continue
        samples=[]
        for args in results['configs']:
            t=time.time();v=evaluate(z,*args)
            print(z,args,round(time.time()-t,1),v,flush=True)
            samples.append(v)
        results['points'][z]=dict(low=samples[0].tolist(),high=samples[1].tolist(),change=(samples[1]-samples[0]).tolist())
        target.write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':study()
