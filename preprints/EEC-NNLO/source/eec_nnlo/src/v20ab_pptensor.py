"""Rational tensor contraction of the complete real PP/PG/GP at z=1/2."""
from v20ab_fastpp import *
from v20ab_fastpp_build import extract,BUILD
from flint import fmpz_mpoly_ctx
import math
from fractions import Fraction
from v20ab_allps import parse as angle_fraction
def folder(z=None):
    if z is None:return BUILD
    f=angle_fraction(z)
    path=ROOT/'build'/('v20ab_general_'+str(f.numerator)+'_'+str(f.denominator))
    path.mkdir(exist_ok=True,parents=True)
    return path
def make(z=None):
    zz=Fraction(1,2) if z is None else angle_fraction(z)
    P,Q=zz.numerator,zz.denominator
    C=fmpz_mpoly_ctx.get(('x','t','h'))
    U,T,H=C.gens()
    raw=extract()
    data={};meta={}
    for side in range(3):
        for bp in range(2):
            tau=1 if bp else T
            s=T if bp else 1
            V=1+T
            D=Q-P+P*U
            A=U*tau*(Q*V-P*(1-U)*tau)
            B=tau*(1-U)*(D*V-P*U*tau)
            W=P*tau**2*U*(1-U)
            m=s*(D*V-P*U*(1-U)*tau)
            if side==2:A,B=B,A
            powers=[[v**i for i in range(16)] for v in (A,B,m,W)]
            for k,fs,terms in raw:
                if int(k.startswith('pg'))!=int(side!=0):continue
                d=sum(terms[0][0][:4]);j=sum(terms[0][0][4:])
                meta[k[2:]+'_'+k[:2]]=dict(fs=fs,nd=d,nl=j)
                poly=0
                rows={}
                for v,c in terms:rows.setdefault(v[:4],[]).append((v[5],c))
                for v,lst in rows.items():
                    a=math.prod(g[q] for g,q in zip(powers,v))
                    poly+=a*sum(c*H**j for j,c in lst)
                div=Q**d if Q>10000 else 1
                data[k+str(side)+str(bp)]=np.array([(*v,int(c)/div if div>1 else int(c)) for v,c in poly.terms()],dtype=np.int64 if z is None else np.float64)
    dest=folder(z);dest.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(dest/'tensor.npz',**data)
    (dest/'tensor.json').write_text(json.dumps(meta),encoding='utf-8')
@lru_cache(None)
def tables(z=None):
    dest=folder(z)
    if not (dest/'tensor.npz').exists():make(z)
    meta=json.loads((dest/'tensor.json').read_text(encoding='utf-8'))
    with np.load(dest/'tensor.npz') as f:return meta,{k:v for k,v in f.items()}
def poly3(table,eta,M,alpha,flip,nl):
    I=table[:,:3].astype(np.int64)
    if flip:I[:,2]=nl-I[:,2]
    E=I@M.T
    shape=E.max(0)+1
    p=np.argsort(-shape)
    V=np.zeros(shape[p])
    V[tuple(E[:,p].T)]=table[:,3]*alpha**I[:,0]
    for i in p:
        A=eta[i][:,None]**np.arange(shape[i])[None,:]
        t=A@V.reshape(shape[i],-1)
        V=np.ascontiguousarray(t.reshape((len(eta[i]),)+V.shape[1:]).transpose(1,2,0))
    return V.transpose(np.argsort(p))

def phi(w):
    v=1-w
    r=np.sqrt(np.maximum(v,1e-16))
    f=(np.log1p(r)-np.log(w)/2)/r
    g=(w*f-1)/(2*np.maximum(v,1e-16))
    j=v<.04
    if np.any(j):
        p=v[j]
        a,b=0,0
        for i in range(15,-1,-1):
            a=a*p+1/(2*i+1)
            b=b*p-1/((2*i+1)*(2*i+3))
        f[j]=a;g[j]=b
    return f,g,-.5/r,-.25*w/r**3

def density(kind,bits,e,eta,z=None):
    meta,data=tables(z)
    z=.5 if z is None else z
    frac=angle_fraction(z)
    P0,Q0=frac.numerator,frac.denominator
    if Q0>10000:P0,Q0=z,1.
    side=['PP','PG','GP'].index(kind)
    M=np.array(e['M'],int)
    par=[v.reshape(tuple(len(v) if i==j else 1 for j in range(3))) for i,v in enumerate(eta)]
    I,T,H=[math.prod(p**q[i] for p,q in zip(par,M)) for i in range(3)]
    alpha=np.sqrt(1-z)/(1+np.sqrt(1-z))
    U=alpha*I
    t,s=(1/(1+T),T/(1+T)) if bits[1] else (T/(1+T),1/(1+T))
    h,r=(1/(1+H),H/(1+H)) if bits[2] else (H/(1+H),1/(1+H))
    du=Q0-P0+P0*U
    X=Q0*U/du;Y=1-U;g=z*X*Y
    d=1-g;W=t*t*g;A=t*X*(1-z*t*Y);B=t*Y*(1-z*t*X)
    x=X*t;y=Y*t
    if side==2:A,B,x,y=B,A,y,x
    m=s*(1-g*t);u=h*m;Z=z*m/(1-z+z*m)
    oneZ=(1-z)/(1-z+z*m)
    am=A+m;bm=B+m;au=A+u;bu=B+u;gram=t*t*d*d
    L26=u+B*(h+r*oneZ);L53=u+A*(h+r*oneZ)
    c26=A*L26;c53=B*L53
    high=h+r*(A+B+W);low=h+r*W;d4=h*high+r*W
    atoms=locals()
    b={}
    for key,rec in meta.items():
        lab,pre=key.split('_')
        if (pre=='pp')!=(side==0):continue
        tab=data[pre+lab+str(side)+str(bits[1])]
        val=poly3(tab,eta,M,alpha,bits[2],rec['nl'])
        den=math.prod(atoms[j] for j in rec['fs'])*(du*(1+T)**2)**rec['nd']*(1+H)**rec['nl']
        b[lab]=val/den
    J=det(tuple(map(tuple,M)))*I*T*H/math.prod(par)
    common=J*Q0*alpha*t*d*(x*y)**2/(24*du*(1+T)**2*(1+H)**2*h)
    m3=(au+h*am)/2;d3=au*h*am
    F=phi(d3/m3**2)
    zc=0
    if side==0:
        c=(h*am*bu+h*bm*au+r*r*m*W)/2
        mu=(bu+h*bm)/2;v=bu*h*bm
        zc=b['Z']
        base=b['const']+zc*np.log(Z)
        N=b['S3']/m3;L=b['L53'];NU=b['S6']/mu;LU=b['L26']
        J0=b['J3161']/c;J1=0
    else:
        c=(h*am*high+au*low+r*r*m*W)/2
        mu=(high+low)/2;v=d4
        base=b['const']
        N=b['S3']/m3;L=b['L53'];NU=b['S4']/mu;LU=b['L54']
        J0=(b['J3141']+(b['J3142']*m3+b['J3241']*mu)/c)/c
        J1=2*(b['J3142']*(m3-c*mu/v)+b['J3241']*(mu-c*m3/d3))/c**2
        L26=h+r*(B+W+A*oneZ)
    G=phi(v/mu**2)
    P=phi(d3*v/c**2)
    base+=N*F[0]+NU*G[0]+L*np.log(L53**2/d3)+LU*np.log(L26**2/v)+J0*P[0]+J1*P[1]
    rates=[M[:,1] if bits[1] else np.zeros(3,int),*e['chi'].values()]
    cols=[zc,N*F[2]-L,NU*G[2]-LU,J0*P[2]+J1*P[3]]
    D=np.stack([(common*sum(c*r[i] for c,r in zip(cols,rates))).ravel() for i in range(3)])
    return u.ravel(),(common*base).ravel(),D
def compare():
    errors=[]
    with ctx.workdps(70):
        for k,b,e in charts():
            val=np.array([[.375],[.496],[.562]])
            u,x,d=density(k,b,e,val)
            rad=np.prod(val**np.array(e['M']),axis=0)
            alpha=np.sqrt(2)-1
            psi=alpha*rad[0]
            X=2*psi/(1+psi)
            original=[X*(1+1/np.sqrt(2))]+[2*j/(1+j) for j in rad[1:]]
            w=np.exp(np.linalg.solve(np.array(e['M']).T,np.log(original)))
            jac=np.prod(w/val[:,0])/np.prod(1+np.array([psi,*rad[1:]]))
            for shift in [[0]*3,[1,-2,3]]:
                v,f=node(k,'.5',b,e['M'],w,shift)
                t=float((x+np.asarray(shift)@d).item())
                errors.append((abs(t-float(f)*jac)/(1+abs(t)),k,b,e['M'],t,float(f)*jac))
    print(max(errors),flush=True)
    return max(errors)
def total(n,scale=1,power=1,select=None,z=None):
    out=[];t0=time.time()
    x=nodes(n)
    sc=np.broadcast_to(scale,(3,))[:,None]
    deg=np.broadcast_to(power,(3,))[:,None]
    den=sc+(1-sc)*x
    eta=(x/den)**deg
    jac=deg*sc/den*eta/x
    indices=np.array([a.ravel() for a in np.meshgrid(*([np.arange(n)]*3),indexing='ij')])
    pref=np.prod(np.take_along_axis(jac,indices,1),axis=0)
    for j,(k,b,e) in enumerate(charts()):
        if select is not None and j not in select:continue
        u,f,D=density(k,b,e,eta,z)
        v=contract(x[indices],indices,pref,deg[:,0],e['mass'],u,f,D,n)
        out.append(dict(kind=k,bits=b,M=e['M'],series=v.tolist()))
    return dict(n=n,scale=scale,power=power,charts=out,coeffs=np.sum([r['series'] for r in out],axis=0).tolist(),seconds=time.time()-t0)
if __name__=='__main__':
    for s in sys.argv[1:]:
        if s=='make':make()
        elif s=='check':compare()
        elif s=='refine':
            for n,scale in [(54,1.15),(58,1.55)]:
                v=total(n,scale,select=[2,6,9])
                print(n,v['coeffs'],v['seconds'],flush=True)
                (ROOT/f'results/v20ab_pptensor_refine_{n}.json').write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
        elif s.isdigit():
            a=total(int(s),1.3 if '--map' in sys.argv else 1)
            print(s,a['coeffs'],a['seconds'],flush=True)
            path=ROOT/f'results/v20ab_pptensor_{s}{"m" if "--map" in sys.argv else ""}.json'
            path.write_text(json.dumps(a,indent=2)+'\n',encoding='utf-8')
