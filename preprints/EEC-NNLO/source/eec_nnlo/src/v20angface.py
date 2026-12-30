"""Independent pointwise check of the single-angular images against the full five-leg traces.
The pair has labels 0,1. We compare after averaging its relative direction, before energy integration.
"""
import v19forest as raw
from v19forest import np,T,gamma,root,json,measure,combinations,permutations,v11col
from functools import lru_cache
def metric(en,Y):
    s=en[:,None]*en[None,:]*np.sum((Y[:,None,:]-Y[None,:,:])**2,axis=2)
    return s
def test(z):return 6*z*(1-z)
def born4(s,b):
    P,num,den,A,Z,F=raw.four()
    X=np.array([s[i,j]for i,j in combinations(range(4),2)])[P]
    U=X@A.T;U[:,0]=1
    y=np.column_stack([X,np.full(len(P),-b)])
    W=np.prod(y[:,None,:]**num,axis=-1)/np.prod(U[:,den],axis=-1)
    dc=(W@F.T)
    return [(p.index(0)>=2,dict(zip(v11col.read().keys(),w))) for p,w in zip(permutations(range(4)),dc)]
def predict(en,Y,b):
    h=1+b;x=en[0]/(en[0]+en[1]);X=x*(1-x)
    P=en.copy();P[0]+=P[1]
    I=[0,2,3,4];s=metric(en,Y);u=metric(P,Y)
    def load(d,I):
        H,W=measure(d,I,test)
        return W*H**(2-5*h)
    def cut(r):return np.exp(-gamma*r)/r
    def beam(d,I):
        return load(d,I),born4(d[np.ix_(I,I)],b)
    merged=beam(u,I)
    small={a:beam(s,[1-a,2,3,4]) for a in [0,1]}
    def at(F,N,f):
        def q(y):return 2/(1-y)-2+h*(1-y)
        pg=N*(1/X-2+X)+f*(1-2*X/h)
        pq=F*(q(x)+q(1-x))/2
        def ans4(data,wr):
            fac,B=data
            return fac*sum((F*m['F']+N*m['A'])*wr(g)+(f*m['D']+(F-N/2)*m['E'])*wr(False)for g,m in B)/24
        R=4*ans4(merged,lambda g:pg if g else pq)
        S=2*sum(cut(en[a]/en[1-a])*ans4(small[a],lambda g:2*(N if g else F))for a in [0,1])
        O=D=0
        def three(d,I,l):
            H=sum(d[i,j] for i,j in combinations(I,2))
            for g in I:
                i,j=[k for k in I if k!=g]
                t,r=d[i,g],d[j,g]
                tr=h*(2*d[i,j]*H+h*(t*t+r*r)+2*b*t*r)/(t*r)
                def dip(i,j,y=1):
                    return raw.dip(d,i,j,l)*np.exp(-gamma*(d[i,l]+d[j,l]/y)/d[i,j])
                def color(i,j):return N if g in (i,j) else 2*F-N
                w=sum(color(i,j)*dip(i,j) for i,j in combinations(I,2))
                def change(i,y):
                    return sum(color(i,j)*(dip(i,j,y)-dip(i,j))for j in I if j!=i)
                yield tr*load(d,I)/3,g,w,change
        for l in [2,3,4]:
            # Neither clustered daughter was removed in S.
            K=[i for i in I if i!=l]
            for tree,g,w,change in three(u,K,l):
                if g==0:S+=tree*pg*(w+(change(0,x)+change(0,1-x))/2)
                else:S+=tree*sum(q(y)*(F*w+(F-N/2)*change(0,y)+N/2*change(0,1-y))/2 for y in [x,1-x])
            for a in [0,1]:
                p=1-a;r=en[a]/en[p]
                for tree,g,w,change in three(s,[p]+K[1:],l):
                    c=2*(N if g==p else F)
                    D+=tree/2*cut(r)*c*w
                    O+=tree/2*cut(r)*(2*c*w+N*change(p,r))
        for tree,g,w,change in three(u,[2,3,4],0):
            D+=tree*pg*w
        for a in [0,1]:
            p=1-a;r=en[a]/en[p]
            for tree,g,w,change in three(s,[2,3,4],p):
                O+=tree*N*cut(r)*w
        return np.array([R,S,D,O,R-S-D+O])
    a=at(1,0,0);d=at(0,1,0)
    return np.array([a,at(1,1,0)-a-d,d,at(1,0,1)-a,at(0,1,1)-d,0*a]).T
def direct(en,Y,b,t):
    d=Y.shape[1]
    ret=np.zeros((5,6),dtype=T)
    for e in np.eye(d,dtype=T):
        for sign in (-1,1):
            y=Y.copy();y[1]+=sign*t*e
            s=metric(en,y);total=s.sum()/2
            ret+=10*s[0,1]*total**(-5*(1+b))*raw.eval5(s/total,b,test)/(2*d)
    return ret
def run():
    rows=[]
    for b in map(T,['0','.5']):
        D=int(2+2*b)
        Y=np.array([[.3,.6,.4],[.3,.6,.4],[1.5,-.4,.1],[-.6,1.,.2],[-.4,-.4,1.8]],dtype=T)[:,:D]
        for data in [[.35,.7,.62,.85,1.3],[.9,.17,1.3,.28,1.25]]:
            en=np.array(data,dtype=T)
            ex=predict(en,Y,b)
            for t in ['.016','.004','.001']:
                v=direct(en,Y,b,T(t))
                err=np.max(abs(v-ex),axis=1)/np.max(abs(ex),axis=1)
                print(float(b),data[0],t,err,flush=True)
                if err.max()>.01:print(v,ex)
                rows.append(dict(b=float(b),energies=data,t=float(t),observed=v.tolist(),prediction=ex.tolist(),scaled=err.tolist()))
    return rows
if __name__=='__main__':
    (root/'results/v20angface.json').write_text(json.dumps(run(),indent=1,default=float)+'\n',encoding='utf-8')
