"""Independent check against 18 positive azimuthal nodes and split polar arcs."""
from v20singreal import *
def independent(z,plwk,N):
    from v20sing_rrcircle import geometry,rule
    from v20srr import batch
    P,L,w,*K=plwk
    K=np.array(K);K=K/np.linalg.norm(K)
    bx=np.sqrt(z*P/(1-z))
    h=K[2];j=K@np.array([2*bx,0,1-bx**2])/(1+bx**2)
    shift=lambda x: (1+x-(1-x)*L**2)/(1+x+(1-x)*L**2)
    v=[h,j,shift(h),shift(j),1.]
    cuts=sorted(set(v+[-x for x in v]))
    x,wt=np.polynomial.legendre.leggauss(N)
    q=np.array([[w,1-w,1]])
    nodes=[];forms=[];weights=[]
    for a,b in zip(cuts,cuts[1:]):
        for mu,alpha in zip((a+b+(b-a)*x)/2,wt*(b-a)/4):
            par=(z,bx,K[0]/(1+K[2]),K[1]/(1+K[2]),L,np.sqrt((1-mu)/(1+mu)))
            _,_,_,B,_,c,m=geometry(par,q)
            nodes.append(c);forms.append(m[0]);weights.append(alpha)
    F=np.array(forms);c=np.array(nodes)
    phi,weight=rule(F,.3781)
    wtot=(np.array(weights)[:,None]*weight).ravel()
    C=c[:,0,None,:]+c[:,1,None,:]*np.cos(phi)[:,:,None]+c[:,2,None,:]*np.sin(phi)[:,:,None]
    pts=np.tile(np.r_[z,P,L,B,K,K],(len(wtot),1));pts[:,6:9]=C.reshape(-1,3)
    res=batch(z,pts,rule=q,direct=True,slow=True)
    return wtot@res[:,:3]
def run():
    data=[]
    for z,x in [(.5,[.37,.6,.42,.3,.4,np.sqrt(.75)]),(.37,[.23,.94,.7,.41,-.7,-.17]),(.99,[.18,.29,.52,.36,-.78,.31]),(.01,[.74,.82,.12,.86,-.21,-.41])]:
        vals=project(z,[x],prec=2,tol=0)[0]
        row=dict(z=z,point=x,analytic=vals[:3].tolist(),diagnostic=vals[3:6].tolist(),direct=[])
        for n in (8,16,32):
            y=independent(z,x,n)
            err=np.max(abs(y-vals[:3]))
            print(z,n,vals[:3],y,err,flush=True)
            row['direct'].append(dict(n=n,values=y.tolist(),max_error=float(err)))
        data.append(row)
    (ROOT/'results/v20singreal_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    guard()
    run()
