"""Analytic projection of both soft axes; compare independently with local masks."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc_bulk import *
from v20np5fa_joint import axes,cap,endcap,angular,tail_integral,nodes
def joint(n=66,m=50):
    L=J=0.
    for a,l,r,p in hard():
        A,B,H=map(np.exp,(l,r,p))
        L+=float(a.sum())
        J+=float((a*(l+r-p+2*(l+r+p-2*np.log(A*B+H*A+H*B)))).sum())
    W=U=0.
    with mp.workdps(35):
        for c in charts():
            g,e=map(int,c[11:13])
            if c[10]&3!=3:continue
            sc=4*int(c[9])/(g*e)
            for z in axes(c):
                a,b=map(float,cap(*z))
                W+=sc*L*a;U+=sc*(L*b+J*a)
    A,B,ell,w=angular(n);p,q,d=A
    x,wt=nodes(m)
    xi=np.log(p)[:,:,None]*(x-.5)-.5*np.log(q)[:,:,None]
    j2=np.sum(w*np.log(p)*np.sum(tail_integral(p[:,:,None],q[:,:,None],d[:,:,None],xi)*wt,axis=-1))
    k=endcap(n)
    row=k*L/2
    row[:,1]+=k[:,0]*J/2
    row[2,1]+=L*j2
    out=dict(n=n,m=m,L=L,J=J,cap=[W,U],adjacent=row.sum(0).tolist(),parts=row.tolist(),sum=(row.sum(0)+[W,U]).tolist())
    return out
def mc(n,seed):
    x=qmc.Sobol(8,scramble=True,seed=seed).random_base2(n)
    d=charts()
    g=d[(d[:,10]&3)==3]
    y=np.zeros((len(x),2,3))
    for t in range(2):
        u=density(x,mode=4,d=g[(g[:,5]>0)==t])
        y[:,0]+=u[:,[4,8,12],2:].sum(1)
        if t:y[:,1]+=u[:,[6,10,14],2:].sum(1)
    return y.mean(0),y.std(0)
def verify(n,first,count):
    table=[joint(q)for q in (40,64,96)]
    print(table[-1],flush=True)
    A=[];B=[]
    for seed in range(first,first+count):
        a,b=mc(n,seed);A.append(a);B.append(b)
    mat=np.array(A);v=mat.mean(0);s=mat.std(0,ddof=1)/np.sqrt(count)
    print('replicas',v,'se',s,'point sd',np.mean(B,axis=0),flush=True)
    save('soft',dict(n=n,seed=first,count=count,grids=table,replicas=mat.tolist(),mean=v.tolist(),se=s.tolist()))
if __name__=='__main__':
    verify(*map(int,sys.argv[1:]))

