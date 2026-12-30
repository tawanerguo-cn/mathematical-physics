"""Independently project the identical-quark piece, with and without the
one-loop logarithm multiplying C40(1234), excluding the dual issue.
"""
import csv,ctypes as ct,json,os,subprocess,sys,argparse
import numpy as np
from mpmath import mp
from scipy.stats import qmc
from reference_reduce import ROOT,OUT
import nlo

def library():
    dest=ROOT/'build'/'nsref'/'exchange.so'
    dest.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17','-fPIC','-shared',
         str(ROOT/'src'/'nsref_exchange.cpp'),'-o',str(dest)],check=True)
    fun=ct.CDLL(str(dest)).nsref_exchange
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fun.argtypes=[ct.c_double,ct.c_size_t,arr,arr]
    fun.restype=None
    return fun

def run(power,rep,seed):
    fun=library()
    zs=(ROOT/'data'/'nine_z.txt').read_text().split()
    estimates=np.empty((rep,len(zs),3))
    for j in range(rep):
        pts=qmc.Sobol(4,seed=seed+j,scramble=True).random_base2(power)
        assert np.all((pts>0)&(pts<1))
        for i,z in enumerate(zs):
            fun(float(z),len(pts),pts,estimates[j,i])
    assert np.isfinite(estimates).all()
    names=['NLO_identical','NNLO_exchange','direct']
    (OUT/'nsref_exchange_raw.json').write_text(json.dumps(dict(power=power,rep=rep,seed=seed,
        zs=zs,columns=names,values=estimates.tolist()),indent=2)+'\n')
    def err(x):return x.std(ddof=1)/np.sqrt(len(x))
    rows=[]
    mp.dps=35
    for i,z in enumerate(zs):
        x=estimates[:,i,:]
        known=float(nlo.identical(z))
        row=dict(z=z,known=known)
        for k,name in enumerate(names):
            row[name]=x[:,k].mean()
            row[name+'_err']=err(x[:,k])
        row['NLO_abs_diff']=abs(x[:,0].mean()-known)
        row['NLO_pull']=(x[:,0].mean()-known)/err(x[:,0])
        diff=x[:,1]-x[:,2]
        row['sym_diff']=diff.mean()
        row['sym_diff_err']=err(diff)
        # The unweighted part of 4*h*C40 is precisely 40/9*B_id.
        # Coefficient fixed algebraically, not fitted to these samples.
        adjusted=x[:,1]+40/9*(known-x[:,0])
        row['with_exact_constant']=adjusted.mean()
        row['with_exact_constant_err']=err(adjusted)
        print(z,'NLO pull',round(row['NLO_pull'],3),'NNLO',row['with_exact_constant'],
              err(adjusted),'diff pull',round(diff.mean()/err(diff),3))
        rows.append(row)
    with (OUT/'nsref_exchange.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--power',type=int,default=15)
    p.add_argument('--rep',type=int,default=16)
    p.add_argument('--seed',type=int,default=47079)
    a=p.parse_args()
    run(a.power,a.rep,a.seed)
