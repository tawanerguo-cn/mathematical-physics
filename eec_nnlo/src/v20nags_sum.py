"""Laurent moments for the two FAf secondary measurements."""
from v20nags_eval import *
def unit(n,rad=False,power=1):
    if rad:x=nodes(n);w=None
    else:
        a,b=np.polynomial.legendre.leggauss(n);x=(1+a)/2;w=b/2
    if power==1 or rad:return x,w
    y=(x**power)/(x**power+(1-x)**power)
    return y,w*power*y*(1-y)/(x*(1-x))
def evaluate(gs,i,n,nt=None,np0=None,nq=None,nh=None,powers=(1,1,1,1),lift=(5,1),details=False,raw=True,scale=1,chunk=None,z=z):
    z=Fraction(str(z))
    Z=float(z)
    if not 0<Z<1:raise ValueError('Open angle required')
    tp,pp,qp,hp=powers
    T,wt=unit(nt or n,False,tp)
    if chunk is None and np.prod([nt or n,np0 or n,nq or n,nh or n])>250000:
        blocks=int(np.ceil(np.prod([nt or n,np0 or n,nq or n,nh or n])/250000))
        return sum(evaluate(gs,i,n,nt,np0,nq,nh,powers,lift,details,raw,scale,b,z)
                   for b in np.array_split(np.arange(len(T)),min(len(T),blocks)))
    if chunk is not None:
        T=T[chunk]
        wt=wt[chunk]
    H,wh=unit(nh or n,not gs,hp)
    P,wp=unit(np0 or n,gs,pp)
    Q,wq=unit(nq or n,False,qp)
    x0=P if gs else H
    fac=scale+(1-scale)*x0
    powr=pp if gs else hp
    x1=x0/fac
    xa=x1**powr
    xb=(1-x1)**powr
    x2=xa/(xa+xb)
    dx=powr*xa*xb/((xa+xb)**2*x1*(1-x1))
    if gs:P=x2
    else:H=x2
    P=P[:,None];Q=Q[None,:]
    if gs:
        a=P*Q if i==1 else P
        b=P*Q if i==0 else P if i==1 else Q
        q=a*(2-a)
        q1=q/(1-a)**2
        if Z==.5:
            pc=2*q1/(1+np.sqrt(1+8*q1/(1-a)**4))
        else:
            C=(1-Z)*(1+q1)**2
            B=Z*(1-Z+(1-2*Z)*q1)
            R=np.sqrt(B**2+4*C*Z**2*q1)
            pc=np.where(B>=0,2*Z**2*q1/(B+R),(R-B)/(2*C))
        w=pc/(1+pc)
        p=w+(1-w)*b if i<2 else w*b
        J=2*(1-a)*((1-w)*P if i<2 else w)
        br=int(i==2)
    else:
        q=Q;J=1/(1+np.sqrt(1-Z));p=J*P;br=i
    val,rate,reg,other,beta=density(gs,br,T,p,q,H,lift,True,z)
    if raw:rate=0
    if not gs:
        reg=other
    if gs:
        W=(J*wq)[...,None,None]*wt[:,None]*wh[None,:]
        g=2
        x=x0[:,None,None,None]
        jj=np.s_[:,None,None,None]
    else:
        W=(J*wp[:,None]*wq[None,:])[...,None,None]*wt[:,None]
        g=1
        x=x0
        jj=np.s_[None,None,None,:]
    W=W*(scale*dx/fac**2)[jj]
    g=int(g*powr)
    rate=rate*powr
    mu=matrix(x.size,g,2)
    l=np.log(reg/x**g)
    ft=x*(val-rate*np.log(x))*W
    r=x*rate*W
    m=mu[0,:,0][jj]
    m1=mu[1,:,0][jj]
    L=mu[0,:,1][jj] if gs else 0
    L1=mu[1,:,1][jj] if gs else 0
    L2=mu[2,:,1][jj] if gs else 0
    a=L*r
    b=m*ft+(L1+L*l)*r
    c=(m1+m*l)*ft+(L2+L1*l+L*l*l/2)*r
    if details:
        print('norm',np.max(np.abs(val)),np.max(np.abs(beta)),np.max(beta/(np.abs(val)+1)),np.sum(np.abs(c)),np.sum(abs(m1*x*W)*beta))
    return np.array([np.sum(v,dtype=np.longdouble) for v in [a,b,c]],float)
def spectrum(z,n=20,scale=1):
    """Return direct [residue,finite] pairs, in GS(nu), SS(delta) order."""
    z=Fraction(str(z))
    return {name:sum(evaluate(gs,i,n,powers=(2,2,2,2),scale=scale,z=z)[1:]
                     for i in range(3))
            for gs,name in [(True,'GS'),(False,'SS')]}

if __name__=='__main__':
    import sys
    for op in sys.argv[1:]:
        start=time.time()
        gs=op[0]=='g'
        ans=[]
        n=int(op[2:])
        for i in (range(3)if op[1]=='a' else [int(op[1])]):
            u=evaluate(gs,i,n,details=True)
            print(op,i,u,round(time.time()-start,2),flush=True);ans.append(u)
        print('tot',sum(ans),flush=True)






