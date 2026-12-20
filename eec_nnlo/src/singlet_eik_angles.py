"""Independent fixed-z subtracted RR check. Uses 7 scaled Sobol coordinates."""
from pathlib import Path
import json,sys,ctypes,subprocess,argparse
import numpy as np
from scipy.stats import qmc
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[1]

def compiled():
    libpath=ROOT/'build/singlet_eik_angles.so'
    libpath.parent.mkdir(exist_ok=True)
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(ROOT/'src/singlet_eik_angles.cpp'),'-o',str(libpath)],check=True)
    lib=ctypes.CDLL(str(libpath))
    dptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.eik_angle.argtypes=[ctypes.c_int,ctypes.c_double,dptr,dptr]
    lib.eik_angle.restype=None
    lib.eik_real.argtypes=[ctypes.c_int,dptr,dptr]
    lib.eik_real.restype=None
    return lib

def verify(lib):
    from singlet_eik_rr import draw
    import singlet_eik_tree as tree
    import singlet_eik as e
    rng=np.random.default_rng(12)
    vals=[]
    for j in range(60):
        pt,jac,x,n,w=draw(rng.uniform(.07,.93,size=8))
        p=e.recoiled(pt,x,n)
        mat=2*(p*e.ETA)@p.T
        s=np.ascontiguousarray(mat[np.triu_indices(5,1)])
        a=np.empty(1)
        lib.eik_real(1,s,a)
        truth=tree.real(p)
        vals.append(abs(float(a[0]/truth-1)))
    assert max(vals)<1e-7
    return max(vals)

def run(power=15,shifts=8,seed=235690,resume=False):
    lib=compiled()
    data={'power':power,'shifts':shifts,'first_seed':seed,
          'scope':'RR only. Fixed-pair recoil, stripped kappa. Same-line, cross-line, qg, sum, phase density (single-pair), with independent Wick and invariant code.',
          'max_relative_spinor':verify(lib),'points':[]}
    ref=json.loads((ROOT/'results/singlet_fixed_r.json').read_text())['rows']
    outfile=ROOT/'results/singlet_eik_angles.json'
    if resume and outfile.is_file():
        old=json.loads(outfile.read_text())
        assert old['power']==power and old['shifts']==shifts and old['first_seed']==seed
        data['points']=old['points']
    for row in ref:
        if any(r['z']==row['z'] for r in data['points']):continue
        z=float(row['z'])
        trials=[]; maxima=[]; splits=[]
        for i in range(shifts):
            points=qmc.Sobol(7,scramble=True,seed=seed+i).random_base2(power)
            out=np.empty((len(points),4))
            lib.eik_angle(len(points),z,points,out)
            assert np.isfinite(out).all()
            f=np.column_stack([out[:,:3],out[:,:3].sum(axis=1),out[:,3]])
            trials.append(f.mean(axis=0))
            splits.append(f[:len(f)//2].mean(axis=0))
            maxima.append(abs(f).max(axis=0))
        a=np.array(trials)
        val=a.mean(axis=0)
        err=a.std(axis=0,ddof=1)/np.sqrt(shifts)
        prev=row['estimates'][-1]
        r=np.array(prev['mean']+[prev['total']])
        sr=np.array(prev['se']+[prev['total_se']])
        norm=quad(lambda t:t*t*(1-t)**4/(1-z*t)**3/3072,0,1,epsabs=1e-18)[0]
        pull=(val[:4]-r)/np.hypot(err[:4],sr)
        out=dict(z=row['z'],mean=val.tolist(),se=err.tolist(),half_mean=np.mean(splits,axis=0).tolist(),
                 old_method_pull=pull.tolist(),normalization_check=norm,all_scrambles=a.tolist(),
                 max_abs=np.max(maxima,axis=0).tolist())
        data['points'].append(out)
        print(z,val,err,pull,(val[-1]/norm-1),flush=True)
        (ROOT/'results/singlet_eik_angles.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--power',type=int,default=15)
    p.add_argument('--shifts',type=int,default=8)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    run(a.power,a.shifts,resume=a.resume)
