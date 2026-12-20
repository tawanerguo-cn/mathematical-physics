"""Checks by direct Clifford matrices and alternate Lorentz-boost coordinates in D=8."""
from mi3_trace import *
from mi3_reduce import weights
from mi3_eval import exact
from abrr_tree import spin,bar,gamma,tau,sl,e,event,dot,eta,inv
import numpy as np
from scipy.special import beta,betaincinv,gamma as gam
from scipy.stats import qmc
import mpmath as mp

def cliff(p,D=4):
    a,b,c,d,g=p
    K=c+d;L=K+g
    G=gamma.copy()
    for _ in range((D-4)//2):
        h=np.linalg.multi_dot(list(G))
        h=h/np.sqrt((h@h)[0,0])
        G=np.array([np.kron(t,np.eye(2)) for t in G]+[1j*np.kron(h,t) for t in tau[:2]])
    n=2**((D-4)//2)
    met=np.array([1]+[-1]*(D-1))
    s=dot(K,K);m=dot(L,L)
    def prop(t):return np.kron(sl(t),np.eye(n))/dot(t,t)
    def join(A,B):return np.einsum('mij,mkl,m->ijkl',A,B,met)
    def pol(A,r):return np.einsum('mij,m->ij',A[:4],eta*r)
    def outer(A,B):return np.einsum('ij,kl->ijkl',A,B)
    A,B,C,E=[np.kron(f,np.eye(n)) for f in [bar(a),spin(b),bar(c),spin(d)]]
    P,Q,R,S=map(prop,[a+g,-b-K,-b-L,-b-g])
    T,U=map(prop,[c+g,-d-g])
    j=C@G@E
    summ=np.zeros((8,8))
    for w,H in enumerate(G):
        J=A@H@R@G@B
        for t,V in enumerate(G):
            M=np.array([
                join(A@V@P@H@Q@G@B,j)/s,
                join(A@H@R@V@Q@G@B,j)/s,
                join(A@H@R@G@S@V@B,j)/s,
                join(J,C@V@T@G@E)/m,
                join(J,C@G@U@V@E)/m,
                join(J,j)*((-L-K)[t] if t<4 else 0)/(s*m),
                outer(pol(J,K-g),j[t])/(s*m),
                outer(J[t],pol(j,g+L))/(s*m)]).reshape(8,-1)
            summ+=met[w]*met[t]*(M@M.conj().T).real/n**2
    return summ

def denoms(S):
    ik,il,ih,ij,kl,kh,kj,lh,lj,hj=S
    d={'R':ij,'m':kl+kh+lh,'s':lh,'Q':kl+kh+lh+kj+lj+hj,'k':kj,'l':lj,'h':hj,'t':lh+lj+hj}
    return {k:d[v[4][0]]*d[v[4][1]]*d[v[4][2]] for k,v in DIA.items()}

@lru_cache(None)
def grouped(D):
    rows=load()
    denoms=defaultdict(lambda:defaultdict(lambda:np.zeros(3)))
    mons=set()
    for name,terms in rows.items():
        a,b=name.split('_');w=np.array(weights(name))/4
        den=''.join(sorted(DIA[a][4]+DIA[b][4]))
        for p,ds,m in terms:
            if (w!=0).any():denoms[den][tuple(ds)]+=w*(m*D**p)
    clean={}
    for name,tab in denoms.items():
        good={k:v for k,v in tab.items() if (v!=0).any()}
        if good:
            clean[name]=good
            mons.update(good)
    mons=sorted(mons)
    mat=np.zeros((len(clean),3,len(mons)))
    for i,row in enumerate(clean.values()):
        for k,v in row.items():mat[i,:,mons.index(k)]+=v
    return np.array(mons),list(clean),mat.reshape(-1,len(mons))

def evaluate(S,D):
    ik,il,ih,ij,kl,kh,kj,lh,lj,hj=S
    d={'R':ij,'m':kl+kh+lh,'s':lh,'Q':kl+kh+lh+kj+lj+hj,'k':kj,'l':lj,'h':hj,'t':lh+lj+hj}
    mons,dd,M=grouped(D)
    a,b,c,h=mons.T
    num=(M@(S[a]*S[b]*S[c]*S[h])).reshape(len(dd),3,-1)
    den=np.array([np.prod([d[k] for k in term],axis=0) for term in dd])
    return np.sum(num/den[:,None,:],axis=0).T

def check_cliff():
    rng=np.random.default_rng(83001)
    out=[];tab=load()
    for D,num in [(4,7),(6,3),(8,1)]:
        for i in range(num):
            p=event(rng)
            while min(inv(p))<.006:p=event(rng)
            raw=cliff(p,D);S=inv(p)
            m=denoms(S)
            g=np.zeros_like(raw)
            for name,row in tab.items():
                a,b=name.split('_')
                k,l=list(DIA).index(a),list(DIA).index(b)
                g[k,l]=g[l,k]=sum(D**pw*h*np.prod(S[j]) for pw,j,h in row)/(m[a]*m[b])
            scale=np.sqrt(abs(np.outer(raw.diagonal(),raw.diagonal())))+.01*np.max(abs(raw))
            err=np.max(abs((raw-g)/scale))
            print('gamma',D,i,'scaled diff',err,flush=True)
            assert err<1e-10
            out.append(dict(D=D,point=i,scaled_error=err,M2_norm=np.linalg.norm(raw)))
    return out

def events(t,z,D):
    # direct rest-frame generation in D dimensions, no lightcone fractions
    e=(4-D)/2;b=1-e;h=3-2*e
    x,v,r,c,a,l1,l2,l3=t.T
    # Proposal Dirichlet powers softened against propagator poles
    def sample(u,alpha,beta_):
        r=betaincinv(alpha,beta_,u)
        return r,beta(alpha,beta_)*r**(1-alpha)*(1-r)**(1-beta_)
    x,wx=sample(x,h-1,3-4*e)
    v,wv=sample(v,h-2,2*b-2)
    r,wr=sample(r,2*b-1,b-1)
    c,wc=sample(c,b-1,b)
    def cosine(u,k):return 1-2*betaincinv(k,k,u)
    a=cosine(a,b-.5)
    l1=cosine(l1,b);l2=cosine(l2,b-.5);l3=cosine(l3,b-1)
    y=v*(1-x)/(1-z*x);m=(1-v)*(1-x);M=np.sqrt(m)
    Z=z*m/((1-z*x)*(1-z*y))
    C=np.ones_like(x);O=np.zeros_like(x)
    def stack(*arr):return np.stack(arr,axis=1)
    i=(x*(1-z*y)/(2*M))[:,None]*stack(C,2*np.sqrt(Z*(1-Z)),O,1-2*Z,O)
    j=(y*(1-z*x)/(2*M))[:,None]*stack(C,O,O,C,O)
    direct=stack(2*np.sqrt(c*(1-c))*a,2*np.sqrt(c*(1-c)*(1-a*a)),1-2*c,O)
    k=(r*M/2)[:,None]*stack(C,*direct.T)
    # uniform direction for l in the (lh) rest frame (three independent projections)
    n=stack(l1,np.sqrt(1-l1*l1)*l2,np.sqrt((1-l1*l1)*(1-l2*l2))*l3,
            np.sqrt((1-l1*l1)*(1-l2*l2)*(1-l3*l3)))
    dn=np.sum(n*direct,axis=1)
    m0=M*np.sqrt(1-r);mom=r*M/2;E=M-mom
    l=stack((E-mom*dn)/2,*((m0[:,None]*n+((E-m0)*dn-mom)[:,None]*direct)/2).T)
    a=stack(M,O,O,O,O)-k-l
    S=np.array([2*(p[:,0]*q[:,0]-np.sum(p[:,1:]*q[:,1:],axis=1)) for p,q in combinations([i,k,l,a,j],2)])
    fac=wx*wv*wr*wc*(x*y)**(h-1)*r**(h-2)*(1-x)/(1-z*x)*m**(1-2*e)*(1-r)**(-e)
    fac*=((z*(1-z)*c*(1-c))**(-e)/beta(b,b)**2)
    fac*=(np.exp(np.euler_gamma*e)*gam(b)/gam(2*b))**3/(64*b)
    return fac[:,None]*evaluate(S,D)

def qcheck(exp=14,reps=12):
    outputs=[]
    for z in [.25,.5,.75]:
        vals=[]
        for i in range(reps):
            v=qmc.Sobol(8,seed=212345+i).random_base2(exp)
            samples=np.concatenate([events(a,z,8) for a in np.array_split(v,max(1,len(v)//1024))])
            vals.append(samples.mean(0))
        m=np.mean(vals,axis=0);se=np.std(vals,ddof=1,axis=0)/np.sqrt(len(vals))
        ref=np.array(list(map(float,exact(-2,z).values())))
        diff=(m-ref)/se
        print('D8',z,m,se,ref,diff,flush=True)
        outputs.append(dict(z=z,reference=ref.tolist(),mean=m.tolist(),se=se.tolist(),pull=diff.tolist(),samples=[a.tolist() for a in vals]))
    return outputs
if __name__=='__main__':
    cc=check_cliff()
    a=qcheck()
    (ROOT/'results/mi3_physical_test.json').write_text(json.dumps(dict(cliff=cc,D8=a),indent=2)+'\n')
