"""Compute the connected single-scale bare RV rows. No four-body UV."""
from pathlib import Path
import json,subprocess,time,argparse
import numpy as np
from v20vvbulk_build import build,exe,root,colors
from v20vvbulk import outpath
import gzip,hashlib

def evaluate(z,n=14,mapping=2,split=.23,order=12,face=1.e-11,only=-1,triangle=False):
    """Return rows (FFF,FFA,FAA,FFf,FAf,Fff), b^-4..0 along the second axis."""
    if not (0<float(z)<1 and 4<=n<=64 and 1<=mapping<=4 and 0<split<1 and 4<=order<=48
            and 0<=face<.001 and only in (-1,0,1)):
        raise ValueError('invalid angle or projection configuration')
    target=exe.with_name('tri.exe')if triangle else exe
    if not target.exists():
        build(triangle)
    raw=subprocess.run([str(target),str(z),str(n),str(mapping),str(split),str(only),str(order),str(face)],
                       cwd=root,check=True,capture_output=True,text=True)
    v=np.fromstring(raw.stdout,sep=' ').reshape((6,5))
    if not np.all(np.isfinite(v)):raise ArithmeticError('nonfinite Laurent coefficient')
    return v

def read(name):
    return json.loads((root/'results'/(name+'.json')).read_text(encoding='utf-8'))

def expected(z):
    old=read('v20rv_wanswer')['all_1plus3'][z]
    bare=np.array(read('v4ledger')['points'][z]['RV_blocks']['Fff'],float)
    one=np.array(old['Fff'][-5:],float)
    return bare*np.array([1,-1,1,-1,1])-one

def comparison(z,x,y):
    ref=expected(z)
    return dict(low=x.tolist(),high=y.tolist(),difference=(y-x).tolist(),
                finite_scaled_angular_shift=(abs(y[:,-1]-x[:,-1])/(1+abs(y[:,-1]))).tolist(),
                Fff_bare_minus_1plus3=ref.tolist(),Fff_high_abs_gap=abs(y[-1]-ref).tolist())

def study(configs,points,half=False,filename='v20vvbulk_angles'):
    path=root/'results'/(filename+'.json')
    info=json.load(gzip.open(outpath,'rt',encoding='utf-8'))
    assert len(info['ids'])==417
    out=dict(scope='Unrenormalized 417 connected one-scale RV rows, all six detector pairs, no UV. Partial graph decomposition.',
             colors=colors,powers=[-4,-3,-2,-1,0],parameter='b=-epsilon',settings='n,mapping,split,special,face',
             configs=configs,raw_rows=len(info['ids']),row_pairs=6*len(info['ids']),
             input_sha256=hashlib.sha256(outpath.read_bytes()).hexdigest(),points={})
    if path.exists():
        prev=read(filename)
        if prev['configs']==list(map(list,configs)) and prev['input_sha256']==out['input_sha256']:
            out['points'].update(prev['points'])
    for z in points:
        if z in out['points']:continue
        x=[]
        for args in configs:
            t=time.time()
            probe=root/'build'/'v20vvbulk'/f'm{args[0]}.txt'
            if half and z=='0.5' and tuple(args[1:])==(2,.23,12,1e-11) and probe.exists():
                a=np.loadtxt(probe,encoding='utf-8')
            else:a=evaluate(z,*args)
            x.append(a)
            print(z,args,round(time.time()-t,2),a[:,-1],flush=True)
        point=comparison(z,x[0],x[-1])
        if len(x)>2:point['middle']=[q.tolist() for q in x[1:-1]]
        out['points'][z]=point
        path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    return out

def evaluate_connected(z,n=14,**kwargs):
    """417 single-scale rows and 224 two-scale rows. No isolated legs, no UV."""
    return evaluate(z,n,**kwargs)+evaluate(z,n,triangle=True,**kwargs)

def tri_study(points):
    from v20vvbulk_tri import path
    configs=[(9,2,.20,11,1e-10),(13,2,.23,12,1e-11)]
    bare=read('v20vvbulk_angles')['points']
    report=dict(scope='224 two-scale triangles; combined with 417 single-scale rows only in connected_641',powers=[-4,-3,-2,-1,0],
                colors=colors,configs=configs,settings='n,mapping,split,special,face',row_pairs=1344,
                input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),points={})
    out=root/'results'/'v20vvbulk_tri_angles.json'
    if out.exists():
        previous=read('v20vvbulk_tri_angles')
        if previous['configs']==list(map(list,configs))and previous['input_sha256']==report['input_sha256']:
            report['points'].update(previous['points'])
    for z in points:
        if z in report['points']:continue
        rows=[]
        for args in configs:
            t=time.time()
            v=evaluate(z,*args,triangle=True)
            rows.append(v)
            print(z,args,round(time.time()-t,1),v[:,-1],flush=True)
        lo,hi=rows
        report['points'][z]=dict(low=lo.tolist(),high=hi.tolist(),shift=(hi-lo).tolist(),
                                 finite_scaled_angular_shift=(abs(hi[:,-1]-lo[:,-1])/(1+abs(hi[:,-1]))).tolist(),
                                 connected_641=(hi+np.array(bare[z]['high'])).tolist())
        out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('points',nargs='*',default=['0.5','0.25','0.75'])
    p.add_argument('--reuse-midpoint',action='store_true')
    p.add_argument('--tri',action='store_true')
    opt=p.parse_args()
    configs=[(n,2,.23,12,1e-11) for n in (10,14,18)]
    if opt.tri:tri_study(opt.points)
    else:study(configs,opt.points,opt.reuse_midpoint)
