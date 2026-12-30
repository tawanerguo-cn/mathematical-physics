"""Analytic local-power contraction of the remaining K orbit. No angular nodes."""
from v20singreal import *
JET=WK/'jet.dll'
def compile_jet():
    emit()
    asm=WK/'jet.s'
    subprocess.run(['g++','-O2','-ffp-contract=fast','-march=native','-mprefer-vector-width=128',
                    '-fno-tree-vectorize','-std=gnu++17','-fno-math-errno','-Ibuild/v20singreal',
                    'src/v20singreal_jet.cpp','-S','-o',str(asm)],cwd=ROOT,check=True)
    txt=asm.read_text(encoding='utf8')
    for a,b in (('movdqa','movdqu'),('movaps','movups'),('movapd','movupd')):
        txt=txt.replace(a,b)
    asm.write_text(txt,encoding='utf8')
    subprocess.run(['g++',str(asm),'-shared','-static','-lquadmath','-o',str(JET)],cwd=ROOT,check=True)
@lru_cache(None)
def jetlib():
    deps=['src/v20singreal_jet.cpp','src/v20singreal.cpp','src/v20singreal_gen.py','results/singlet_eik_wick.json']
    if not JET.exists()or any((ROOT/q).stat().st_mtime>JET.stat().st_mtime for q in deps):compile_jet()
    f=ct.CDLL(str(JET));dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.jet_batch.argtypes=[ct.c_int,ct.c_double,dp,dp,ct.c_int];f.jet_batch.restype=None
    return f
def jets(z,inputs,weighted=True):
    a=np.ascontiguousarray(inputs,dtype='float64')
    assert a.ndim==2 and a.shape[1]==6
    b=np.zeros((len(a),3,14))
    jetlib().jet_batch(len(a),z,a,b,int(weighted))
    if not np.isfinite(b).all():raise ArithmeticError('singular center')
    return b
def contraction(z,P,L,w,y,n=8,weighted=True):
    t=np.tile([P,L,w,y,0.,.5/n],(n,1))
    t[:,4]=(np.arange(n)+.5)/n
    b=jets(z,t,weighted=weighted)
    ans=(b[:,:,:13:2]/np.arange(1,14,2)).sum(axis=(0,2))/n
    return ans,float(np.max(b[:,:,13]))
def adaptive(z,P,L,w,y,tol=2e-10,max_depth=12,weighted=True):
    """Keep a panel only when the last three scaled coefficients are small.
    A tail diagnostic for floating-point use, not a rigorous quadrature bound.
    """
    panels=[(.25,.25),(.75,.25)];acc=np.zeros(3);count=0;leaves=0;peak=0.;history=[]
    for depth in range(1,max_depth+1):
        if not panels:break
        q=jets(z,[[P,L,w,y,mid,h]for mid,h in panels],weighted=weighted)
        count+=len(panels);new=[]
        for (mid,h),coeff in zip(panels,q):
            tail=float(abs(coeff[:,10:13]).max())
            if tail>tol or max(coeff[:,13])>1e-8:
                new.extend([(mid-h/2,h/2),(mid+h/2,h/2)])
            else:
                peak=max(peak,tail);leaves+=1
                acc+=(2*h)*(coeff[:,:13:2]/np.arange(1,14,2)).sum(axis=1)
        history.append([len(panels),len(new)//2]);panels=new
    if panels:raise ArithmeticError("Taylor panels not stable")
    return dict(ans=acc.tolist(),jets=count,leaves=leaves,tail=peak,history=history,tol=tol)
def check(z,P,L,w,y):
    from v20singreal_sum import chart
    a=np.arccos(y)/np.pi
    q=np.tile([np.sqrt(P),L,w,a,0.],(96,1))
    q[:,4]=(np.arange(len(q))+.5)/len(q)
    p,h=chart(z,q);h/=2*np.sqrt(P)*L*np.pi*np.sin(a*np.pi)
    ref=(project(z,p,tol=0)[:,:3]*h[:,None]).mean(axis=0)
    report=dict(params=[z,P,L,w,y],reference96=ref.tolist(),terms=[])
    for n in [2,4,8,16]:
        start=time.time();v,e=contraction(z,P,L,w,y,n)
        err=float(max(abs(v-ref)))
        report['terms'].append(dict(arcs=n,coefficients=13,ans=v.tolist(),angular_error=err,loss=e,seconds=time.time()-start))
        print(z,n,v,ref,err,e,time.time()-start,flush=True)
    report['adaptive']=adaptive(z,P,L,w,y)
    report['adaptive']['error']=float(max(abs(np.array(report['adaptive']['ans'])-ref)))
    return report
if __name__=='__main__':
    guard()
    cases=[(.5,9/16,.6,5/(12*np.sqrt(2)+5),0.),(.37,.29,.71,.38,-.34),(.75,.69,.42,.61,.68)]
    out=[check(*p) for p in cases]
    (ROOT/'results/v20singreal_jet.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
