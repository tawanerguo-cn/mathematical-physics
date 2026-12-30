"""Checks independent tree projection, V pole normalization, scalar triangle, and real soft map."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.integrate import quad
from scipy.spatial.transform import Rotation
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import singlet_fixed as f
import singlet_rv as rv
from singlet_eik_tree import real
from singlet_rv_mc import four
def run():
    out={}
    v=np.random.default_rng(221883).uniform(.05,.95,size=(7,12))
    p,j=four(v[:4],.38)
    u=rv.sym(p)
    rot=Rotation.random(random_state=34092).as_matrix()
    out['tree_projection']=np.max(abs(rv.partial(rv.angles(p),(0,1,2,3),False)[0]-u['tree']))
    out['rotation']=np.max(abs(u['matched']-rv.sym(p,rot)['matched']))
    out['permutation']=np.max(abs(u['matched']-rv.sym(p[:,[3,2,0,1]])['matched']))
    def av(order):
        t=p[:,order]
        a=2*f.dot(t[:,0],t[:,3]);b=2*f.dot(t[:,1],t[:,2])
        return f.born(t)*2*np.log(a*b)/16
    orders=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]]
    out['V_pole']=np.max(abs(sum(av(q) for q in orders)/4-u['pole']))
    a,b,c=.22,.16,1.
    # Feynman parameters (u v,u(1-v),1-u) integrated over u
    def val(t):
        B=c*t+b*(1-t);A=a*t*(1-t)
        return np.log(B/A)/(A-B)
    out['scalar_triangle']=abs(rv.tri(a,b,c)-quad(val,0,1,epsabs=1e-12,epsrel=1e-13)[0])
    e,_=f.radiate(p,v[4:])
    out['unchanged']=np.max(abs(e[:,:2]-p[:,:2]))
    out['conservation']=np.max(abs(e.sum(axis=1)-np.array([1,0,0,0.])))
    out['mass_shell']=np.max(abs(f.dot(e,e)))
    out['collinear_dot']=np.max(abs(f.dot(p,e[:,4,None])-f.dot(e[:,:4],e[:,4,None])))
    if (ROOT/'build/reference_rr.so').exists():
        a=f.rr(v,.38);b=f.rr(v,.38,f.compiled())
        out['cpp_python']=np.max(abs(a-b)/np.maximum(1,abs(a)))
    assert max(out.values())<1e-8,out
    for x in [1e-3,1e-5,1e-7]:
        v[4]=x;e,_=f.radiate(p,v[4:])
        def diff(o):
            return np.array([real(t) for t in e[:,o+[4]]])/(f.born(p[:,o])*f.local(p[:,o],e[:,4]))-1
        out['soft_'+str(x)]=np.max(np.abs([diff([0,1,2,3]),diff([0,2,1,3])]))
    assert out['soft_1e-07']<.0005 and out['soft_1e-07']<out['soft_1e-05']/50,out
    print(out)
    (ROOT/'results/singlet_fixed_tests.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':run()
