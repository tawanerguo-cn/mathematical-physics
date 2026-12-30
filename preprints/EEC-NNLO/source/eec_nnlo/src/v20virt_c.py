"""Direct C-parameter integration of H4. Symmetric energy/angle partition, one dipole.
No EEC angle interpolation. No normalized-to-total shift.
"""
import json,sys,time
import numpy as np
from scipy.stats import qmc
from v20virt_grid import root,edges,hard,colors,col,soft,idx,run,qv,gv,pv,Z,Rlog
W=np.array([64/27,16/3,12,40/9,10,25/3])
def mass(a,b,h,x,t,c,mode='hard',scaled=False):
    s=mode in ('S','O');q=mode in ('C','O')
    X=x*0 if s else x
    T=t*0 if q else t
    tau=b if scaled=='pair' else a+b if scaled else 1.
    d=1-T+tau*X*T
    y=tau*X*T/d
    ay=1-y
    p=1-X
    # Values stripped of x and t, retaining all smooth factors.
    m=tau*T/d
    U=(np.sqrt(b)-np.sqrt(m*p*h))**2+2*np.sqrt(m*p*b*h)*(1-c)
    V=(np.sqrt(p*b)-X*np.sqrt(m*h))**2+2*X*np.sqrt(m*p*b*h)*(1+c)
    S=np.stack([ay*h,ay*a,a*ay*p,U,V,tau*a/d],axis=-1)
    if not s:S[:,[1,3,5]]*=X[:,None]
    if not q:S[:,5]*=T
    alt=b+y*(1-b)
    J=2*tau*ay*a/d**2*(2*a*a/(a*a+alt*alt))
    if not s:J*=X**2
    if not q:J*=T
    if mode=='hard':
        E=np.stack([sum(S[:,j] for j,e in enumerate(edges) if i in e)for i in range(4)],axis=-1)
        weight=np.array([E[:,j]/E[:,i]+E[:,i]/E[:,j]for i,j in edges]).T/S
        wij=weight[:,5]/np.sum(weight,axis=-1)
        Ca=3*sum(S[:,k]*(1-S[:,k]/(E[:,i]*E[:,j]))for k,(i,j) in enumerate(edges))
        return S,J*wij*Ca
    C3=6*h*a*b/((h+a)*(h+b)*(a+b))
    J*=C3
    if mode=='S':
        wi=(a+b)/S[:,5]
        wi/=((a+h)/S[:,1]+(b+h)/S[:,3]+(a+b)/S[:,5])
        z=2/(h/(S[:,1]*S[:,3])+a/(S[:,1]*S[:,5])+b/(S[:,3]*S[:,5]))
        return np.log(z/4),lambda l:soft(S,l-np.log(2))*((J*wi)[:,None])
    if mode=='C':
        return np.log(tau*a*x*x*(1-x)),lambda l:col(h,a,b,x,l+np.log(tau*a*x))*((J/(tau*a*x))[:,None])
    if mode=='O':
        def overlap(L,M):
            ell=L-np.log(2)
            s=ell+M+np.log(tau*a)
            def piece(h,a,b,g):
                t,r,u=hard(h,a,b)
                def val(F,N,f):
                    G=F*(r+2*qv)+N*(u+2*gv+3*Z)+f*2*pv
                    v=N*(np.log(a)+np.log(b)) if g else (2*F-N)*np.log(h)+N*np.log(a)
                    return t*((N if g else F)*(G-N*ell*s)+N*v*ell/2)
                return colors(val)
            return (2*C3*(2*a*a/(a*a+b*b)))[:,None]*(piece(h,a,b,True)+piece(a,b,h,False)+piece(b,a,h,False))
        return np.log(tau*a/4),overlap
def unit(nodes,quad=False,diagnostic=False,scaled=False):
    p,r,X,t,phi=nodes.T
    if scaled:h=1-p;a=p*r;b=p*(1-r)
    else:h=p*r;a=1-p;b=p*(1-r)
    jac=p
    x=X/2
    L=np.log(X);M=np.log(t)
    c=np.cos(np.pi*phi)
    def geom(mode):return mass(a,b,h,x,t,c,mode,scaled)
    ev,j=geom('hard')
    val=run(ev,quad) if callable(quad)==False else quad(ev)
    H=val*j[:,None]
    s,A=geom('S')
    l,B=geom('C')
    o,C=geom('O')
    if diagnostic:
        return H,A(L),B(M),C(L,M),Rlog(ev),s+2*L,l+M,o+2*L+M
    def Px(func,s):
        U=s[:,None]/2
        p=func(1);q=func(-1);r=func(0)
        return U*(r-U*(p-q)/4+U*U*((p+q)/2-r)/3)
    def Py(func,s):
        U=s[:,None]
        d=func(0)
        return U*(d-U*(func(1)-d)/2)
    r0=C(0,0);rr=C(1,0)
    rL=(rr-C(-1,0))/2
    rM=C(0,1)-r0
    rLL=rr-rL-r0
    rLM=C(1,1)-rr-rM
    D=o[:,None]
    # X^2 T, dlog X dlog T.
    O=D**2/2*(r0/2-D*(rL/2+rM)/6+D**2*(rLL/2+rLM/2)/24)
    return (H-A(L)-B(M)+C(L,M))*(jac/(X*t))[:,None]+O*jac[:,None]+(
        Px(A,s)-Px(lambda z:C(z,M),o+M))*(jac/t)[:,None]+(
        Py(B,l)-Py(lambda z:C(L,z),o+2*L))*(jac/X)[:,None]
def sample(n,seed,quad=False,scaled=False,recheck=None):
    nodes=qmc.Sobol(5,scramble=True,seed=seed).random_base2(n)
    jac=np.ones(len(nodes))
    exps=[(0,1.6,1.35),(1,1.25,1.45),(2,1.55,1.),(3,1.6,1.65)]
    if scaled:exps=[(0,2.25,1.3),(1,1.,1.75),(2,1.55,1.),(3,1.65,1.2)]
    if scaled=='pair':exps=[(0,1.9,1.7),(1,1.,1.7),(2,1.75,1.),(3,1.45,1.85)]
    for col,p,q in exps:
        u=nodes[:,col].copy()
        d=u**p+(1-u)**q
        nodes[:,col]=u**p/d
        jac*=u**(p-1)*(1-u)**(q-1)*(p*(1-u)+q*u)/d**2
    nodes[:,4]/=2
    vals=unit(nodes,quad,scaled=scaled)
    nodes[:,4]+=.5
    vals=(vals+unit(nodes,quad,scaled=scaled))/2
    if recheck is not None:
        leading=np.argsort(abs((vals@W)*jac))[-5:]
        u=nodes[leading].copy()
        hi=unit(u,True,scaled=scaled)
        u[:,4]-=.5
        hi=(hi+unit(u,True,scaled=scaled))/2
        for i,a,b,c in zip(leading,u,hi,vals[leading]):
            recheck.append(dict(seed=seed,point=int(i),coordinates=a.tolist(),
                extended=float(c@W*jac[i]/len(nodes)),quad=float(b@W*jac[i]/len(nodes))))
    return vals*jac[:,None]
def debit():
    d=json.loads((root/'results/v20virt_moment.json').read_text(encoding='utf-8'))
    return np.array([float(y.split()[0].lstrip('['))for y in d['moments']['C']['sum']])
def main(n,count,quad=False,scaled=False):
    tic=time.perf_counter()
    rows=[];bounds=[]
    dest=root/f'results/v20virt_c_{n}{"_quad" if quad else ""}{"_pair" if scaled=="pair" else "_scaled" if scaled else ""}.json'
    seed0=78203
    for i in range(count):
        y=sample(n,seed0+i,quad,scaled=scaled)
        v=y.mean(0)-debit()
        peak=float(np.max(abs(y@W))/len(y))
        print(i,np.round(v,3),v@W,peak,time.perf_counter()-tic,flush=True)
        rows.append(v);bounds.append(peak)
        t=np.array(rows)
        out=dict(scope='C-weight test of H4 only. Scrambled Sobol, not certified. Includes its R4 soft and collinear debit.',n=n,count=i+1,
                 colors=['FFF','FFA','FAA','FFf','FAf','Fff'],seed0=seed0,quad=quad,scaled=scaled,debit=debit().tolist(),
                 rows=t.tolist(),mean=t.mean(0).tolist(),sample_sd=t.std(0,ddof=1).tolist()if i else None,
                 SU3nf5=dict(rows=(t@W).tolist(),mean=float((t@W).mean()),sample_sd=float((t@W).std(ddof=1))if i else None,peak=bounds))
        dest.write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]),'--quad'in sys.argv,'pair' if '--pair'in sys.argv else '--scaled'in sys.argv)
