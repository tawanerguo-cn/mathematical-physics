"""Mixed GG: reconstruct all spinors, compare with ordered Gram and test boundaries."""
from v20mixgg import ROOT,json,batch,local,qmc,np
from v20mixspin import ref
from math import sin,pi,sqrt,log
def image(r,z,sec):
    b,l,t,m,q,psi,phi=r
    p=sin(pi*q/2)**2
    dp=pi*sin(pi*q)/2
    chi=t*np.exp(2j*pi*psi)
    w=((1+chi)/(1-chi))**2
    f=np.exp(2j*pi*phi)
    if sec<4:
        ga=m*(b if sec&1 else 1)/2
        qq=m*(1 if sec&1 else b)/2
        gi=1-qq if sec>=2 else qq
        ratio=gi/(1-gi)*abs(w)**2
        U=l*min(1,ratio);V=l*min(1,1/ratio)
        measured=[0,1];hidden=2;angles=[f,w/abs(w),1]
        d=[ga,gi]
        wt=4/((1-ga)*(1-qq))
        peel=l**2*t**2*b**(1 if sec&1 else 2)
    else:
        measured=[1,2];hidden=0
        if sec==8:
            U,V=b,l
            gj=m/2
            gi=gj/(gj+(1-gj)*abs(w)**2)
            angles=[1,f*w/abs(w),f];d=[gi,gj]
            wt=2/(1-gj)
        else:
            U,V=sin(pi*b/2)**2,sin(pi*l/2)**2
            angles=[1,np.exp(2j*pi*psi),f]
            d=[sin(pi*t/2)**2,sin(pi*m/2)**2]
            wt=pi*pi/2
        peel=U*V
    A=1-U;B=1-V
    lam=np.array([[sqrt(A),0],[0,sqrt(B)],[0,0],[0,0],[0,0]],dtype=complex)
    lam[hidden+2]=[sqrt(U),sqrt(V)]
    ii,jj=[2+k for k in measured]
    for k,a in zip(measured,d):lam[k+2]=[sqrt(a),sqrt(1-a)*angles[k]]
    def edges():return abs(lam[:,0,None]*lam[None,:,1]-lam[:,1,None]*lam[None,:,0])**2
    S=edges()
    W=S[ii,jj]
    if sec==9:wt/=W
    Ci=S[ii].sum()-W;Cj=S[jj].sum()-W
    Z=W*(1-U*V)/(Ci*Cj)
    if Z>=z:return np.zeros(2)
    M=(1-Z)/(1-z)
    lam[ii]*=sqrt(Cj*(M**p-1)/W)
    lam[jj]*=sqrt(Ci*(M**(1-p)-1)/W)
    S=edges()
    H=S.sum()/2
    assert abs(H*S[ii,jj]/(S[ii].sum()*S[jj].sum())-z)<1e-11
    u,v=abs(lam[2:,:].T)**2
    rho=u*v
    p0=np.array(angles)
    arg=np.r_[A,B,u,v,p0.real,p0.imag]
    g=ref(arg)
    val=wt*dp*log(M)*g/(z*z*(1-z)*H**3*A*B)
    reg=rho[0]*sqrt(rho[1]*rho[2])*S[3,4]/H**3/peel
    return np.array([val,log(reg)])

def verify(z):
    rng=np.random.default_rng(220993)
    x=rng.uniform(.12,.88,(160,7))
    loc=local(x,z)
    # At lambda=0 the unmeasured colored leg reduces to a soft dipole.
    # Rotate the photon together with the measured colored leg at finite t.
    chi=x[:,2]*np.exp(2j*pi*x[:,5])
    w=((1+chi)/(1-chi))**2
    a=x.copy();a[:,1]=1e-40
    c=a.copy();c[:,6]+=np.angle(w)/(2*pi)
    gs=local(c,z)[:,:4,0]
    g0=local(a,z)[:,4:8,0]
    soft=float(np.max(abs(gs-g0*(w.real/abs(w))[:,None])/(1+abs(g0))))
    b=x.copy();b[:,2]=1e-19
    dr=local(b,z)
    direction=float(np.max(abs(dr[:,:4]-dr[:,4:8])/(1+abs(dr[:,4:8]))))
    q=1-x[:,:2]+x[:,:2]**2/2
    collinear=float(np.max(abs(loc[:,[11,10],0]-q*loc[:,9,0,None])/(1+abs(loc[:,9,0,None]))))
    assert max(soft,direction,collinear)<1e-11,(soft,direction,collinear)
    # Check the complex disk Jacobian independently with a finite difference.
    def map_(t,y):return 2*(np.log(1+t*np.exp(1j*y))-np.log(1-t*np.exp(1j*y)))
    h=4e-6
    t=x[:,2];y=x[:,5]*2*pi
    dt=(map_(t+h,y)-map_(t-h,y))/(2*h)
    dy=(map_(t,y+h)-map_(t,y-h))/(2*h)
    disk=float(np.max(abs((dt.conj()*dy).imag*abs(w)*t/abs(1-w)**2-1)))
    assert disk<1e-7
    gram={}
    for sec in (0,1,2,3,8,9):
        pick=[]
        for i,row in enumerate(x):
            if sec==9:
                g=batch(row,z,mode=10)[0,4]
                U,V=np.sin(np.pi*row[:2]/2)**2
                denom=(np.pi/np.tan(np.pi*row[:2]/2)).prod()
                value=g[3]/denom+(1-U+U**2/2)*(1-V+V**2/2)*g[0]
                theory=np.array([value])
            else:theory=loc[i,sec]
            if abs(theory[0])<1e-6:continue
            u=image(row,z,sec)[:len(theory)]
            pick.append(float(max(abs(theory-u)/(1+abs(theory)))))
            if len(pick)>=4:break
        gram[str(sec)]={'n':len(pick),'max_scaled':max(pick,default=0)}
        assert max(pick,default=0)<2e-8,(z,sec,pick)
    cm=qmc.Sobol(7,scramble=True,seed=943).random_base2(9)
    g=batch(cm,z,mode=187)
    h=batch(cm,z,mode=187,prec=True)
    r=batch(cm,z,mode=187,prec=True,tiny=1e-44)
    precision=float(np.max(abs(g-h)/(1+abs(h))))
    cutoff=float(np.max(abs(h-r)/(1+abs(h))))
    assert precision<1e-4 and cutoff<1e-5
    return dict(gram=gram,disk_jacobian=disk,direction=direction,collinear=collinear,soft=soft,
                double_vs_long=precision,endpoint=cutoff)
if __name__=='__main__':
    allchecks={}
    for z in (.25,.5,.75):
        allchecks[str(z)]=verify(z)
        print(z,allchecks[str(z)],flush=True)
    (ROOT/'results/v20mixgg_check.json').write_text(json.dumps(allchecks,indent=1,allow_nan=False)+'\n',encoding='utf8')
