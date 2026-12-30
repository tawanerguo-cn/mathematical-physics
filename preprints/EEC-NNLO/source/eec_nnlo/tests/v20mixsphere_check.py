"""Check the sum of sphere partitions against the original gluon Gram."""
from v20mixsphere import *
from v20mixspin import ref

def polar(a):
    Z,A,B=a[:3];u=a[3:];p=np.sqrt(u)
    mat={}
    for i in [*np.flatnonzero(u<Z),3]:
        if i==3:
            direction=np.r_[0,-p[2],p[1]]/np.sqrt(1-u[0]);shift=0
        else:
            direction=(np.eye(3)[i]-p[i]*p)/np.sqrt(1-u[i])
            shift=-np.sqrt(u[i]*(1-Z)/(Z*(1-u[i])))
        mat[i]=(direction,np.cross(p,direction),shift)
    return mat

def check(a,pure=False):
    Z,A,B=a[:3];u=a[3:];p=np.sqrt(u)
    H=A*B+A+B+Z
    mat=polar(a);rng=np.random.default_rng(70105)
    if pure and len(mat)>1:mat.pop(3)
    tests=[]
    for _ in range(5):
        q=rng.normal(size=3)+1j*rng.normal(size=3)
        q-=p*(p@q);q/=np.linalg.norm(q)
        b=np.sqrt(1-Z)*p+np.sqrt(Z)*q
        v=abs(b)**2
        K=abs(p[1]*b[2]-p[2]*b[1])**2
        reg=u[0]*v[0]*np.sqrt(u[1]*v[1]*u[2]*v[2])*K
        xi=np.r_[A,B,u,v,(b/abs(b)).real,(b/abs(b)).imag]
        if pure:
            import abel5,v20purespin
            want=abel5.compute(v20purespin.invariants(xi))*(A*B)**2/192
            reg=np.prod(u*v)
        else:want=ref(xi)/reg
        got=0.;dif=[]
        for i,(h,d,shift) in mat.items():
            x=h@q-shift;y=d@q
            f=np.angle(x);g=np.angle(y)
            R=np.sqrt(1-(shift*np.sin(f))**2)-shift*np.cos(f)
            t=abs(x)/R
            val,ln=local(a,[i,t,f/(2*np.pi),g/(2*np.pi)],True,pure)[0]
            smooth=pure and i==3
            got+=val if smooth else val/abs(x)**2
            beta=0 if smooth else 2 if pure or i in [0,3]else 1
            dif.append(ln+beta*np.log(t)-np.log(reg/H**3))
        tests.append([abs(want-got)/(1+abs(want)),max(map(abs,dif))])
    return np.asarray(np.max(tests,0),dtype=float).tolist()

def diagnostics(z,Z,u,levels):
    a=arg(z,Z,u)
    errors=check(a)
    print('Gram',z,Z,errors,flush=True)
    assert max(errors)<2e-8
    obj=dict(z=z,Z=Z,u=u,raw_error=errors,rows=[])
    for n,method in levels:
        ts=time.perf_counter();m=2*n
        r=integral(a,n,m,method)
        values=r.sum(0)
        print('sphere',Z,n,method,values,values[1:].sum(),flush=True)
        obj['rows'].append(dict(n=n,m=m,method=method,parts=r.tolist(),total=values.tolist(),
                finite=values[1:].sum(),seconds=time.perf_counter()-ts))
    return obj
if __name__=='__main__':
    tab=[]
    for j,(z,Z,u) in enumerate(examples()):
        levels=([(3,1),(5,1),(8,1),(10,2)] if j==0 else
                [(6,1),(10,1),(16,1),(21,2)] if j==1 else
                [(8,1),(15,1),(24,1),(28,2)])
        tab.append(diagnostics(z,Z,u,levels))
    (ROOT/'results/v20mixsphere.json').write_text(json.dumps(tab,indent=1,allow_nan=False)+'\n',encoding='utf8')
