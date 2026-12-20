"""Gauge, colour, soft and polarization checks of the non-singlet five-body tree subset."""
from abrr_tree import *
from abrr_angles import outer,polar,project,cos_density
from abrr_wick import tensor,TAU
import json
def color(N):
    T=[]
    for i,j in combinations(range(N),2):
        a=np.zeros((N,N),complex)
        a[i,j]=a[j,i]=.5
        T.append(a)
        a=np.zeros((N,N),complex)
        a[i,j]=-.5j
        a[j,i]=.5j
        T.append(a)
    for j in range(1,N):
        T.append(np.diag([1]*j+[-j]+[0]*(N-j-1))/np.sqrt(2*j*(j+1)))
    T=np.array(T)
    a=np.einsum('aim,bmj,bkl->aijkl',T,T,T,optimize=True)
    b=np.einsum('bim,amj,bkl->aijkl',T,T,T,optimize=True)
    P=(a+b)/2
    M=a-b
    S=P.transpose(0,3,4,1,2)
    V=np.array([P,S,M]).reshape(3,-1)
    C=(N-1/N)/2
    G=(V@V.conj().T).real/N/(C/2)
    expected=np.array([[C-N/4,2*C-3*N/4,0],[2*C-3*N/4,C-N/4,0],[0,0,N]])
    return float(np.max(abs(G-expected)))
def born(p):
    p1,p2,p3,p4=p
    K=p3+p4
    j=bar(p3)@gamma@spin(p4)
    s=dot(K,K)
    def prop(x):return sl(x)/dot(x,x)
    out=0.
    for eps in e[1:]:
        H=sl(eps)
        J=bar(p1)@(gamma@prop(p1+K)@H+H@prop(-p2-K)@gamma)@spin(p2)
        amp=np.einsum('mij,mkl,m->ijkl',J,j,eta)/s
        out+=np.linalg.norm(amp)**2
    return out
def soft(c):
    rng=np.random.default_rng(7331)
    p=event(rng)
    p[4]*=c
    K=p.sum(axis=0)
    p=boost(p,K*eta)/np.sqrt(dot(K,K))
    b=born(p[:4])
    vals=sums(p)
    return [float(vals[name]*dot(p[i],p[4])*dot(p[i+1],p[4])/(2*dot(p[i],p[i+1])*b)-1) for i,name in [(0,'P'),(2,'S')]]
def direct6(r,n):
    # Embed 4D momenta in 6D and use an 8x8 Clifford representation, tr normalized to 4.
    p1,p2,k,K=r
    g5=1j*gamma[0]@gamma[1]@gamma[2]@gamma[3]
    G=np.array([np.kron(g,np.eye(2)) for g in gamma]+[1j*np.kron(g5,h) for h in tau[:2]])
    metric=np.r_[eta,-1.,-1.]
    a,b=np.kron(bar(p1),np.eye(2)),np.kron(spin(p2),np.eye(2))
    def prop(z):return np.kron(sl(z),np.eye(2))/dot(z,z)
    U=p1+K+k
    V=p2+K+k
    photon=-G[1:]
    gluon=np.array([np.kron(sl(y),np.eye(2)) for y in basis(k)]+[-G[4],-G[5]])
    def current(F,H,W):
        A=0
        for R,S,l,m in [(F,W,k,K),(W,F,K,k)]:
            L=prop(p1+l)
            Rb=prop(-p2-m)
            A+=a@(R@L@S@prop(U)@H+R@L@H@Rb@S+H@prop(-V)@R@Rb@S)@b
        return A
    H=np.array([[current(F,h,G) for h in photon] for F in gluon])
    I=np.sum(np.abs(H)**2,axis=(0,1,3,4))/2
    nn=np.einsum('xymij,m->xyij',H,n*metric)
    return np.dot(-metric,I),np.linalg.norm(nn)**2/2
def daughters(r,n):
    K=r[3]
    m=np.sqrt(dot(K,K))
    p3=boost(m*np.r_[1.,n]/2,K)
    return np.array([r[0],r[1],p3,K-p3,r[2]])
def direct_ring(r,z):
    # Four-dimensional individual daughter forward detector integrals.
    K=r[3];s=dot(K,K);E=K[0];delta=s/E**2
    U=K[1:]/E
    phi=2*np.pi*np.arange(8)/8
    def ring(axis,mu):
        i,j=basis(np.r_[1,axis])[:,1:]
        return axis*mu+(i*np.cos(phi)[:,None]+j*np.sin(phi)[:,None])*np.sqrt(1-mu**2)
    def value(n):return sums(daughters(r,n))['P']
    ss=0.
    if delta<z:
        v=np.linalg.norm(U)
        root=np.sqrt(1-delta/z)/v
        for mu in (root,-root):
            ss+=sum(value(n) for n in ring(U/v,mu))/len(phi)*s/(2*z)*delta/(4*v*v*root*z*z)
    mixed=[]
    for p in r[:3]:
        a=boost(p,eta*K)
        h=dot(K,p)/(2*p[0]*E)
        vec=h*a[1:]/a[0]+z*U
        R=np.linalg.norm(vec)
        mu=(h-z)/R
        mixed.append(p[0]*E/R*sum(value(n)*(1+U@n)**2 for n in ring(vec/R,mu))/len(phi))
    return np.r_[ss,mixed]
def checks():
    rng=np.random.default_rng(12507)
    data={'color_gram_abs':{str(n):color(n) for n in [2,3,4,5]},'points':[]}
    while len(data['points'])<8:
        p=event(rng)
        if np.min(inv(p))<.007:continue
        d,v=compare(p)
        a=sums(p[[1,0,2,3,4]]);b=sums(p[[0,1,3,2,4]])
        K=p[2]+p[3];r=np.array([p[0],p[1],p[4],K]);s=dot(K,K)
        n=(p[2]-p[3])/np.sqrt(s)
        G=tensor(r[None,:])[0];t=dot(r,n)
        h=G[1]+sum(G[j+2]*t[u]*t[w] for j,(u,w) in enumerate(TAU))
        exchange=max(abs(a[k]/d[k]-1) for k in 'PSW')
        exchange=max(exchange,max(abs(b[k]/d[k]-1) for k in 'PSW'))
        color_err=max(abs(d[k]/(8*v[k])-1) for k in 'PSW')
        extra=max(abs(probe(p)-probe(p,'python'))/(1+abs(probe(p))))
        n6=np.r_[n*np.sqrt(.6),np.sqrt(.4),0.]
        G6=tensor(r[None,:],6)[0]
        h6=G6[1]+.6*sum(G6[j+2]*t[u]*t[w] for j,(u,w) in enumerate(TAU))
        A6,B6=direct6(r,n6)
        ward6=max(abs(G6[0]/A6-1),abs(h6/B6-1))
        M=polar(r[None,:],4.381)
        ev=float(abs((M[5]-(4.381-1)*M[6]-np.trace(M[7],axis1=1,axis2=2))/M[5])[0])
        q=dict(invariants=inv(p).tolist(),P2=d['P'],S2=d['S'],W2=d['W'],X=d['X'],CF2f=d['CF2f'],CFCAf=d['CFCAf'],
               ward_q=v['photon'],ward_k=v['gluon'],permutation=exchange,
               furry=max(abs(a['X']+d['X']),abs(b['X']+d['X']))/np.sqrt(d['P']*d['S']),
               EERAD_rel=color_err,Fortran_python=extra,wick_D4=abs(2*(G[0]-h)/(s*d['P'])-1),
               wick_D6=ward6,trace_D4381=ev)
        if len(data['points'])<2:
            z=(1+s/K[0]**2)/2
            raw=direct_ring(r,z)
            _,ss,mix=project(r[None,:],z,4)
            q['detector_HPL_free']=float(np.max(abs(np.r_[ss,mix[0]]/raw-1)))
        data['points'].append(q)
    data['maxima']={k:max(x[k] for x in data['points'] if k in x) for k in list(data['points'][0])[7:]}
    data['soft_P_S']={str(x):soft(x) for x in [1.e-3,1.e-5,1.e-7]}
    print(data['maxima'],data['soft_P_S'],data['color_gram_abs'])
    assert max(data['maxima'].values())<1.e-9
    assert max(abs(x) for x in data['soft_P_S']['1e-07'])<1e-4
    (ROOT/'results'/'abrr_checks.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':checks()
