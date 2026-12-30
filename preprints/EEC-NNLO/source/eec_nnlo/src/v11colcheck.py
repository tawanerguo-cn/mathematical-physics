"""Independent explicit matrices and physical polarization tests."""
from v11col import *
import numpy as np,inspect
import v4b_check as v4
def su(n):
    for i,j in combinations(range(n),2):
        z=np.zeros((n,n),complex)
        z[i,j]=.5;z[j,i]=.5
        yield z.copy()
        z[i,j]=-.5j;z[j,i]=.5j
        yield z
    for i in range(1,n):
        yield np.diag([1]*i+[-i]+[0]*(n-i-1))/np.sqrt(2*i*(i+1))
def charges(n):
    t=np.array(list(su(n)))
    m=np.einsum('aik,bkj->ijab',t,t)
    g=np.stack([m,m.swapaxes(2,3)])
    q=np.einsum('aij,akl->ijkl',t,t)
    q=np.stack([q,q.swapaxes(1,3)])
    adj=-2*np.einsum('ijab,cji->abc',m-m.swapaxes(2,3),t)
    def dip(v,gen):
        ax=[np.moveaxis(np.tensordot(a,v,axes=(2,i+1)),1,i+2)for i,a in enumerate(gen)]
        assert np.max(abs(sum(ax)))<1e-13
        r=[]
        for i,j in pairs:
            A=ax[i].swapaxes(0,1).reshape(2,-1)
            B=ax[j].swapaxes(0,1).reshape(2,-1)
            r.append(-2*(A.conj()@B.T).real/n)
        return np.array(r)
    return dip(g,[t,-t.conj(),adj,adj]),dip(q,[t,-t.conj(),t,-t.conj()])
def physical(p,d):
    # add ordered diagonals and a single exchange anchor to the explicit Clifford implementation
    f=inspect.getsource(v4.matrix)
    f=f.replace('FF=FA=direct=X=ghost=0.','U1=U2=Y=FF=FA=direct=X=ghost=0.')
    f=f.replace('                FF+=','''                U1+=w*wx*wy*inner(M,M)/(32*n)
                U2+=w*wx*wy*inner(N,N)/(32*n)
                FF+=''')
    f=f.replace('        X-=','''        Y-=w*inner(m,pair(H,0,3,2,1))/(8*n)
        X-=''').replace('direct,X)','direct,Y,U1,U2)')
    env=vars(v4).copy()
    exec(f,env)
    return env['matrix'](p,d)
def evaluate(data,S,D):
    x=[*map(float,S),2-D/2]
    m={j:sum(S[k] for k,(a,b) in enumerate(pairs) if j>>a&1 and j>>b&1)for j in range(16)}
    def f(p):return sum(float(w)*prod(y**int(z) for y,z in zip(x,k)) for k,w in p.terms())
    return {k:sum(f(p)/prod(m[j]for j in E) for E,p in r.items())for k,r in data.items()}
def run():
    data=read();rows=[]
    for n in [2,3,4]:
        g,q=charges(n)
        F=(n*n-1)/(2*n)
        kappa=(n*n-4)*(n*n-1)/n**2
        W=dict(FFF=F**3,FFA=F**2*n,FAA=F*n*n,FFf=F**2/2,FAf=F*n/2,S=kappa)
        for d in [4,6,8]:
            p=v4.sample(330+n)
            S,(gg,ga,dr,ex,U,V)=physical(p,d)
            from singlet_born import trace
            gs=trace(p,d)[0]
            t=evaluate(data,S,d)
            vals=[]
            for j in range(6):
                a,b=q[j,0]
                if j not in (0,5):a=(a+q[{1:2,2:1,3:4,4:3}[j],0,0])/2
                ref=[U*g[j,0,0]+V*g[j,1,1]-2*ga*g[j,0,1],a*dr,b*ex,(q[j,0,0]-a)*gs/2]
                for r,src in zip(ref,('RRg','RRq','RRi','RRs')):
                    y=sum(W[c]*sum(float(w)*t[k]for k,w in a0.items())for c,a0 in operator(src,j).items())
                    vals.append(abs(y-r)/(1+abs(r)))
                    assert vals[-1]<2.e-10,(j,n,d,src,y,r,gs)
            rows.append([n,d,max(vals)])
    return rows
if __name__=='__main__':
    rows=run()
    print(rows)
    (root/'results/v11colcheck.json').write_text(json.dumps(rows,indent=1)+'\n')
