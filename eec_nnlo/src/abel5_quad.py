"""Direct fixed-angle Sobol integration by boosted three-body decay, independently of phase_mom3."""
from abel5 import *
from scipy.stats import qmc
import numpy as np
import ctypes as ct, subprocess

@lru_cache(None)
def evaluator():
    lib=ROOT/'build/abel5_quad.so'
    lib.parent.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-shared','-fPIC','-std=c++17',str(ROOT/'src/abel5_quad.cpp'),'-o',str(lib)],check=True)
    raw=ct.CDLL(str(lib)).raw
    arr=np.ctypeslib.ndpointer
    raw.argtypes=[ct.c_long,arr(np.float64),arr(np.int32),arr(np.int32),arr(np.float64)]
    raw.restype=None
    rows=[];terms=[];idx={}
    for name,vals in by_dimension(4).items():
        i=len(terms)
        for c,w in vals:terms.append([*(a for pair in w for a in pair),c])
        idx[name]=[i,len(terms)]
    for i,j,sign,mult,name,v in load()[0]:rows.append([*v,*idx[name],sign*mult])
    d=np.array(rows,dtype=np.int32)
    k=np.array(terms,dtype=np.int32)
    def evaluate(s):
        out=np.zeros((len(s),2))
        raw(len(s),np.ascontiguousarray(s,dtype=np.float64),d,k,out)
        return out
    return evaluate

def events(t,z):
    x,v,r,u,phi,w,psi=t.T
    y=(1-x)*v/(1-z*x)
    m=(1-x)*(1-v);M=np.sqrt(m)
    Z=z*m/((1-z*x)*(1-z*y))
    def vec(u,phi):
        s=2*np.sqrt(u*(1-u))
        return np.array([s*np.cos(2*np.pi*phi),s*np.sin(2*np.pi*phi),1-2*u]).T
    def ray(a,n):
        return a[:,None]*np.column_stack([np.ones_like(a),n])
    o=np.zeros_like(x)
    i=ray(x*(1-z*y)/(2*M),vec(Z,o))
    j=ray(y*(1-z*x)/(2*M),vec(o,o))
    nk=vec(u,phi);nl=vec(w,psi)
    k=ray(r*M/2,nk)
    c=np.sum(nk*nl,axis=1)
    E=M-k[:,0];P=k[:,0];L=M*np.sqrt(1-r)
    a=np.column_stack([E-P*c,nl*L[:,None]+nk*((E-L)*c-P)[:,None]])/2
    b=np.column_stack([M,o,o,o])-k-a
    jac=(x*y)**2*(1-x)/(1-z*x)*m*r/2
    return [i,j,k,a,b],jac
def inv(p):
    return np.column_stack([2*(a[:,0]*b[:,0]-np.sum(a[:,1:]*b[:,1:],axis=1)) for a,b in combinations(p,2)])
def check(power=11,shifts=12):
    data={};evaluate=evaluator()
    refs=[json.loads((ROOT/f'results/abel5_angles1{j}.json').read_text())['z'] for j in (1,2)]
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        samples={k:[] for k in ['QQ','QG','GG']}
        for k in range(shifts):
            t=qmc.Sobol(7,seed=45100+k).random_base2(power)
            p,jac=events(t,float(z))
            for name,order,mult in [('QQ',[0,1,2,3,4],1),('QG',[0,2,1,3,4],6),('GG',[2,3,0,1,4],3)]:
                S=inv([p[i] for i in order])
                v=evaluate(S)
                samples[name].append((mult*(jac@v)/len(t)).tolist())
        data[z]={}
        for k,L in samples.items():
            ref=np.array([float(row[z][k]) for row in refs])
            y=np.mean(L,axis=0);se=np.std(L,axis=0,ddof=1)/np.sqrt(shifts)
            pull=(y-ref)/se
            print(z,k,ref,y,se,pull,flush=True)
            data[z][k]=dict(ref=ref.tolist(),qmc=y.tolist(),se=se.tolist(),pull=pull.tolist(),samples=L)
            assert max(abs(pull))<5
    (ROOT/'results/abel5_quad.json').write_text(json.dumps(dict(power=power,shifts=shifts,columns=['L1 J1','L1 J2'],angles=data),indent=1)+'\n')
if __name__=='__main__':check()
