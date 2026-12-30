"""Independent RR angular test on the original trace monomials at d=4.
No common denominator, no partial fractions or elliptic integrals.
"""
from v8ellcheck import raw,maps,sample,edges,root,geometry,Q
from scipy.sparse import csr_matrix
import numpy as np
from flint import arb
import json,time,sys
start=time.monotonic()
def log(*a):print(round(time.monotonic()-start,2),*a,flush=True)
def assemble(j=0):
    mon,table,scale=raw(('RRq','RRi','RRs','RRg'),j)
    log('loaded',len(mon),len(table))
    assert max(map(len,mon))==4
    mid={}
    order=np.array([[mid.setdefault(tuple(sorted(edge[i] for i in p)),len(mid))
                    for p in mon] for edge,_ in maps()],dtype=np.int32)
    m0={}
    denom=np.array([[m0.setdefault(tuple(sorted(mask[x] for x in E)),len(m0))
                    for c,E,row in table] for _,mask in maps()],dtype=np.int32)
    log('labels',len(mid),len(m0))
    colors=sorted(set(c for c,_,_ in table))
    sparse=[]
    for a in colors:
        triplets=[(i,j,int(w*scale)) for i,(c,E,row) in enumerate(table) if c==a for j,w in row.items()]
        i,j,w=np.array(triplets,dtype=np.int32).T
        # Accumulate exact integers first. All possible sums fit in signed int32.
        assert abs(w.astype(np.int64)).sum()*120<2**31
        D=np.zeros((len(m0),len(mid)),dtype=np.int32)
        for s in range(120):np.add.at(D,(denom[s,i],order[s,j]),w)
        C=csr_matrix(D,dtype=np.float64);sparse.append(C)
        log(a,C.nnz)
    return colors,sparse,np.array([p+(10,)*(4-len(p)) for p in mid]),np.array([p+(31,)*(6-len(p)) for p in m0]),scale
def quadrature(n,l,order=0):
    # Independent construction of physical t interval and plane reflection
    z,S,r,q,_=sample()
    def val(a):return int(a.p)/int(a.q)
    z,S=map(val,[z,S]);r=np.array(list(map(val,r)));q=np.array(list(map(val,q)))
    T=z*S/(1-z+z*S)
    d=r*q/T
    u,w,y=np.sqrt(d);s=np.sqrt((1-T)/T)
    a,b,c,e=sorted([(u-w)**2,(u+w)**2,(s-y)**2,(s+y)**2])
    t=(b+c+(c-b)*np.cos(np.pi*(np.arange(l)+.5)/l))/2
    wt=np.pi/(l*np.sqrt((t-a)*(e-t)))
    t=np.tile(t,2);wt=np.tile(wt,2)/2
    v,w=np.polynomial.legendre.leggauss(n)
    v=(v+1)/2;w=w/2
    theta1=np.arccos((t+d[0]-d[1])/(2*u*np.sqrt(t)))
    theta3=np.arccos((s*s-t-d[2])/(2*y*np.sqrt(t)))
    theta3[l:]*=-1
    h=(1-r[2])*(1-q[2])/T-t
    x=(r[0]*q[2]+r[2]*q[0])/T-2*u*y*np.cos(theta1-theta3)
    if order:
        k=order
        nodes,weights=np.polynomial.legendre.leggauss(k)
        # -1/2 integral du/(u*(1-u)) applied to the deviation from the interpolant
        wu=-weights/(1-nodes**2)
        u=(nodes+1)/2
        tot=-wu.sum()
        phi=np.pi*(np.arange(l)+.5)/l
        L=np.log(t[:l]/((t[:l]-a)*(e-t[:l])))-2*np.log((c-b)/4)
        for i in range(1,(l+1)//2):L+=2*np.cos(2*i*phi)/i
        logv=np.full(n,-2.)
        for i in range(2,n,2):
            logv-=2*(2*i+1)*np.polynomial.legendre.legval(2*v-1,[0.]*i+[1.])/(i*(i+1))
        assert abs(np.dot(w,logv)+2)<1e-12
        tw=(L[:,None]-2*logv[None,:]+tot).ravel()
        modify=np.concatenate((tw,tw,np.repeat(wu,n*l)))
        xnew=x[:l]+u[:,None]*(x[l:]-x[:l])
        x=np.concatenate((x,xnew.ravel()))
        h=np.tile(h[:l],2+k)
        wt=np.concatenate((wt,np.tile(2*wt[:l],k)))
        t=np.tile(t[:l],2+k)
    v=np.tile(v,len(t))
    H=1-z*(1-S)*(1-v)
    xi=(1-S)*v/H;xj=(1-S)*(1-v)
    s=z*xi*xj
    edges0=[s]+[(xi-s)*a for a in r]+[(xj-s)*a for a in q]+[np.repeat(S*a,n) for a in (h,x,1-h-x)]
    weights=(np.repeat(wt,n)*np.tile(w,len(t))*v**2*(1-v)**2/H**3)
    if order:
        modify[:2*l*n]+=2*np.log(H[:2*l*n])
        weights*=modify
    return weights,np.array(edges0)
def integrate(data,n,l,order=0):
    return tensor(data,*quadrature(n,l,order))
def tensor(data,weight,s):
    colors,sparse,mon,den,scale=data
    assert s.min()>0 and np.max(np.abs(s.sum(0)-1))<1e-14
    ans={c:np.longdouble(0) for c in colors}
    # Pad shorter monomials and denominator lists with the unit invariant
    for start in range(0,len(weight),96):
        w=weight[start:start+96];x=s[:,start:start+96]
        M=np.prod(np.vstack((x,np.ones(len(w))))[mon],axis=1)
        masses=np.array([sum((x[k] for k,(i,j) in enumerate(edges) if m>>i&1 and m>>j&1),np.zeros(len(w))) for m in range(32)])
        masses[31]=1
        D=np.broadcast_to(w/(12*scale),(len(den),len(w))).copy()
        for i in range(6):D/=masses[den[:,i]]
        for c,A in zip(colors,sparse):
            B=A@M
            B*=D
            ans[c]+=B.sum(dtype=np.longdouble)
    return {c:float(a) for c,a in ans.items()}
def epsilon():
    base=assemble(0);spin=assemble(1)
    obj=dict(method='First epsilon coefficient. Conditional, excludes all outer factors. v,t endpoint logarithms integrated by orthogonal moments.',tests=[])
    for n,l,k in [(20,28,10),(28,42,16),(40,56,22)]:
        a=integrate(spin,n,l);b=integrate(base,n,l,k)
        assert a.keys()==b.keys()
        res={c:a[c]+b[c] for c in a}
        log(n,l,k,res)
        obj['tests'].append(dict(n=n,l=l,k=k,trace=a,weight_and_azimuth=b,total=res))
        (root/'results/v8elleps.json').write_text(json.dumps(obj,indent=1)+'\n')
    delta=max(abs(res[c]-obj['tests'][-2]['total'][c])/(1+abs(res[c])) for c in res)
    log('scaled difference',delta)
    assert delta<1e-5
if __name__=='__main__' and '--eps' in sys.argv:
    epsilon()
elif __name__=='__main__':
    target=json.loads((root/'results/v8period.json').read_text())['values']
    data=assemble()
    obj=dict(method='Raw sparse trace sums in float64, independent v Legendre and t Chebyshev product. No prefactors.',entries={c:int(A.nnz) for c,A in zip(*data[:2])},tests=[])
    for n,l in ((20,28),(36,48),(56,80)):
        r=integrate(data,n,l)
        err={c:abs(x-float(arb(target[c])))/(1+abs(float(arb(target[c])))) for c,x in r.items()}
        log(n,l,r,err)
        obj['tests'].append(dict(n=n,l=l,values=r,scaled_error=err))
        (root/'results/v8elltensor.json').write_text(json.dumps(obj,indent=1)+'\n')
