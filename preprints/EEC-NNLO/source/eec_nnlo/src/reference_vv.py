"""Deterministic delta-projected EERAD3 finite three-body cross-check.
The raw G20 is evaluated separately and is absent from EERAD3's rate.
Convention: coefficient of (Nc-1/Nc) times the ordering weights of
results/amplitude_qqg_angles.json. The ant. subtraction is scheme dependent.
"""
import ctypes as ct
import argparse,csv,itertools,json
from pathlib import Path
import numpy as np
from reference_reduce import ROOT,OUT

LD=np.longdouble
class ThreeBody:
    def __init__(self,path):
        self.lib=ct.CDLL(str(path))
        self.functions=[self.lib.tjme20_,self.lib.tjme11_,self.lib.tjmerr_]
        for fn,k in zip(self.functions,[7,6,6]):
            fn.argtypes=[ct.POINTER(ct.c_double)]*(2+k)
            fn.restype=None

    def __call__(self,y,z):
        y,z=ct.c_double(float(y)),ct.c_double(float(z))
        out=np.zeros((3,7),dtype=LD)
        for i,fn in enumerate(self.functions):
            vals=[ct.c_double() for _ in range(7 if i==0 else 6)]
            fn(y,z,*vals)
            out[i,:len(vals)]=[v.value for v in vals]
        assert np.all(np.isfinite(out))
        return out

def nodes(T,n):
    # r = -ln(t/T). Integrate the large-r tail with Gauss-Laguerre.
    # Its leading piece is at most quartic in r.
    x,w=np.polynomial.legendre.leggauss(n)
    edges=[0,.2,1,4,8,14]
    for a,b in zip(edges,edges[1:]):
        for v,wt in zip((1+x.astype(LD))/2,w.astype(LD)/2):
            t=T*np.exp(-a-v*(b-a))
            yield t,t*wt*(b-a)
    x,w=np.polynomial.laguerre.laggauss(5)
    top=T*np.exp(-LD(edges[-1]))
    for v,wt in zip(x.astype(LD),w.astype(LD)):
        yield top*np.exp(-v),top*wt

def projected(z,amp,n):
    """All six ordered invariant assignments, on half of t=x_i."""
    z=LD(z)
    T=1/(1+np.sqrt(1-z))
    result=np.zeros((3,7),dtype=LD)
    for t,wt in nodes(T,n):
        D=1-z*t
        y=(1-t)/D
        inv=[z*t*y,(1-z)*t/D,1-t]
        assert min(inv)>0 and max(inv)<1
        jac=t**2*y**2/(2*D)
        # Fold the ray in two. Factor 1/8 from CF/4 = (Nc-1/Nc)/8.
        for a,b in itertools.permutations(inv,2):
            result+=amp(a,b)*(wt*jac/4)
    # Eq. (4.17) of hep-ph/0112081 assigns (4/N-N) to G20.
    # The series evaluator strips (N-4/N), i.e. opposite sign.
    result[:,6]*=-1
    return result

def evaluate(so_dir):
    series=json.loads((OUT/'amplitude_qqg_angles.json').read_text())['points']
    orig=ThreeBody(so_dir/'vv_orig.so')
    real8=ThreeBody(so_dir/'vv_real8.so')
    orders=(12,20,32)
    out=[]
    for z in (ROOT/'data'/'nine_z.txt').read_text().split():
        old=projected(z,orig,orders[-1]).sum(axis=0)
        sets=[projected(z,real8,n) for n in orders]
        vals=np.array([a.sum(axis=0) for a in sets])
        target=next(v for k,v in series.items() if float(k)==float(z))
        expected=np.array([LD(target[key]['series']) for key in 'ABCDEFS'])
        diff=vals[-1]-expected
        print(z,'max. rel',float(max(abs(diff/expected))),'max. abs',float(max(abs(diff))),flush=True)
        for j,key in enumerate('ABCDEFS'):
            row=dict(z=z,layer=key,series=expected[j],orig32=old[j],r8_12=vals[0,j],
                 r8_20=vals[1,j],r8_32=vals[2,j],r8_32_F20=sets[-1][0,j],
                 r8_32_F11=sets[-1][1,j],r8_32_FR=sets[-1][2,j],
                 abs_change=abs(vals[2,j]-vals[1,j]),abs_diff=abs(diff[j]),rel_diff=abs(diff[j]/expected[j]),
                 orig_rel_diff=abs((old[j]-expected[j])/expected[j]))
            out.append(row)
    with (OUT/'reference_vv.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    print('max. rel over ABCDEF',float(max(r['rel_diff'] for r in out if r['layer']!='S')))
    print('max. rel over S',float(max(r['rel_diff'] for r in out if r['layer']=='S')))
    assert max(r['rel_diff'] for r in out)<1e-9
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('so_dir',type=Path,nargs='?',default=ROOT/'refs'/'reference')
    evaluate(p.parse_args().so_dir.resolve())
