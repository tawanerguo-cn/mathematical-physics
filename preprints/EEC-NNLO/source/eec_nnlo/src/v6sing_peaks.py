"""High precision replay of the actual largest samples. No clipping."""
import ctypes as ct,subprocess,re,sys
from v6sing import root,work,build,rr,box,rv,qmc,zs,np,json,project
from v6sing_collect import read
def pick(fn,indices=range(2,12)):
    rows=read(fn)
    which=np.argmax(np.array([k['peak'] for k in rows]),axis=0)
    result={}
    for block in sorted(set(which[list(indices)])):
        r=rows[block]
        x=qmc.Sobol(8 if fn=='rr' else 5,scramble=True,bits=52,seed=r['seed']).random_base2(r['power'])
        y=np.concatenate([globals()[fn](v) for v in np.array_split(x,len(x)//1024)])
        for k in indices:
            if which[k]!=block:continue
            i=abs(y[:,k]).argmax()
            at=abs(y[i,k])
            np.testing.assert_allclose(at,r['peak'][k],rtol=1.e-10)
            result.setdefault((r['seed'],int(i)),dict(seed=r['seed'],i=int(i),input=x[i].tolist(),value=y[i].tolist(),cols=[]))['cols'].append(k)
    return list(result.values())
def quad(rows):
    if not (work/'rr.cpp').exists():build()
    c=(work/'rr.cpp').read_text()
    c='#include <quadmath.h>\n'+c.replace('using std::sqrt;','')
    c=re.sub(r'\b(static )?std::(abs|log|cos|sin|exp)\(',lambda m:('f' if m[2]=='abs' else '')+m[2]+'q(',c)
    c=c.replace('sqrt(','sqrtq(').replace('calc<long double>','calc<__float128>').replace('calc<double>','calc<__float128>')
    c=re.sub(r'(\d)L\b',r'\1Q',c)
    (work/'rrq.cpp').write_text(c)
    subprocess.run(['g++','-std=gnu++17','-O1','-fPIC','-shared','rrq.cpp','-lquadmath','-o','rrq.so'],cwd=work,check=True)
    x=np.array([r['input'] for r in rows]);out=np.empty((len(x),12))
    proc=ct.CDLL(str(work/'rrq.so')).rr_mom
    proc.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int];proc.restype=None
    proc(len(x),x.ctypes.data,out.ctypes.data,0,1)
    out[:,2]/=3
    return out
if __name__=='__main__':
    if sys.argv[1]=='pick':
        for name in ('rr','box','rv'):
            rows=pick(name,range(2,12) if name=='rr' else [2,3,7,11])
            (work/('peaks_'+name+'.json')).write_text(json.dumps(rows))
            print(name,len(rows),flush=True)
    elif sys.argv[1]=='quad':
        rows=json.loads((work/'peaks_rr.json').read_text())
        y=quad(rows)
        print(y)

def rvmp(p):
    import types,itertools,singlet_box as b,singlet_rv as r
    from singlet_born import Gs
    from mpmath import mp
    # Re-evaluate the scalar primitives with mpmath, retaining the actual saved float four-vectors.
    args=dict(r.__dict__,np=mp,spence=lambda t:b.li(1-t),tri=b.triangle,
              L0=lambda x,y:b.L0(x/y),L1=lambda x,y:b.L1(x/y))
    def replace(f):return types.FunctionType(f.__code__,args,f.__name__,f.__defaults__)
    args.update(box=replace(r.box),boxfull=replace(r.boxfull))
    primitive=replace(r.primitive)
    F=0
    for axis in np.eye(3):
        k=b.kinematics(p,axis)
        for pol in (k,k.relabel(b.E56)):
            for i,j,h,l in [(1,2,3,4),(2,1,3,4),(1,2,4,3),(2,1,4,3)]:
                x=pol.relabel((i,l,h,j,5,6))
                for state in ['pp','pm']:
                    y=pol.relabel((h,j,i,l,6,5),True) if state=='pp' else pol.relabel((h,j,i,l,5,6))
                    t,f=primitive((x.a,x.b,x.s),state)
                    u,g=primitive((y.a,y.b,y.s),state)
                    F+=mp.re(f*mp.conj(u)+t*mp.conj(g))/4
    a,c,d,e,f,g=(k.s[i,j] for i,j in itertools.combinations(range(1,5),2))
    G=Gs(a,c,d,e,f,g)
    def corr(i,j):
        s=k.s[i,j]
        z=s/(4*mp.mpf(p[i-1][0])*p[j-1][0])
        return mp.log(s)**2+22*mp.log(s)/3-mp.log(z)**2-2*b.li(1-z)
    return F/16+G*(corr(1,3)+corr(2,4)-corr(1,4)-corr(2,3))/32

def replay4(name,rows):
    from mpmath import mp
    import singlet_box as b
    from singlet_box_mc import gluon_first
    from singlet_rv_mc import four
    from v6sing import weight4
    v=np.array([r['input'] for r in rows])
    p,j=(gluon_first if name=='box' else four)(v.T)
    with mp.workdps(42):
        y=np.array([float((b.kernel if name=='box' else rvmp)(legs)) for legs in p])
    return weight4(p,j*y,j)
def check(save=False):
    out={}
    for name in ('rr','box','rv'):
        rows=json.loads((work/('peaks_'+name+'.json')).read_text())
        z=quad(rows) if name=='rr' else replay4(name,rows)
        for r,ref in zip(rows,z):
            r['check']=ref.tolist()
            r['max_scaled_gap']=float(np.max(abs(r['value']-ref)/(1+abs(ref))))
        out[name]=rows
        print(name,max(r['max_scaled_gap'] for r in rows),flush=True)
    if save:
        (root/'results/v6sing_peaks.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__' and sys.argv[1]=='check':check(True)
