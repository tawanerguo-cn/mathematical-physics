"""Monitor the remaining angular contributions, omitting the integrated double face."""
from v20np5fa_probe import *
def targets(z):return np.array(load('faces_'+str(z))['total'])
def groups(d):
    return [d[d[:,1]==4],d[(d[:,0]==0)&(d[:,1]!=4)],d[d[:,0]>0]]
def density(z,X,modes=(81,83,123),beta=(1,3,3),power=2.5,long=False,tiny=1e-30,splitenergy=False,maps=None):
    u=X[:,4]
    ans=[]
    for m,(d,mode,b)in enumerate(zip(groups(cells(True,splitenergy)),modes,beta)):
        if mode&128:d=d[(d[:,5]==0)|(d[:,6]==0)]
        x=X.copy()
        fac=1
        if maps is not None:
            c=np.asarray(maps[m],float)
            assert len(c)==5 and np.min(c)>0
            den=1+(c[:4]-1)*X[:,:4]
            x[:,:4]=X[:,:4]*c[:4]/den
            fac=np.prod(c[:4]/den**2,axis=1)
            b*=c[4]
        if m==2:
            v=u**b;w=(1-u)**b
            x[:,4]=v/(v+w)
            jac=b*(u*(1-u))**(b-1)/(v+w)**2
        else:
            x[:,4]=1-u**b
            jac=b*u**(b-1)
        x[:,4]=np.clip(x[:,4],np.nextafter(0.,1.),np.nextafter(1.,0.))
        a=evaluate(z,d,x,split=True,mode=mode,power=power,long=long,tiny=tiny)
        ans.append(a*(jac*fac)[:,None,None])
    return np.array(ans)
def analyze(z,n,seed,**kw):
    x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
    a=density(z,x,**kw)
    f=a.sum(0);v=f[:,4:].sum(1);w=f[:,:4].sum(1)
    print('faces',w.mean(0)-targets(z),'diff',v.mean(0)+counter(z)+targets(z),flush=True)
    print('full',f.sum(1).mean(0)+counter(z),'std ang',v.std(0).round())
    for m,y in enumerate(a):
        r=y[:,4:].sum(1)
        print(['qq','qg','gg'][m],r.mean(0).round(2),'std',r.std(0).round(),'split',y[:,4:,4].std(0).round(),flush=True)
    return a
if __name__=='__main__':analyze(.5,11,61002)


def pilot(z,tag,seed,n,count,**kw):
    t=time.perf_counter();obs=[]
    for j in range(count):
        name='scan_%s_%s_%d'%(tag,z,seed+j)
        path=root/('results/v20np5fa_'+name+'.json')
        if path.exists():d=load(name)
        else:
            x=qmc.Sobol(7,scramble=True,seed=j+seed).random_base2(n)
            y=density(z,x,**kw)
            assert np.isfinite(y).all()
            u=y.sum(0)
            i=np.argmax(abs(u[:,12:,4].sum(1)))
            d=dict(z=z,tag=tag,n=n,seed=j+seed,options=kw,split=y.mean(1).tolist(),
                   std=y.std(1).tolist(),maxima=(np.max(abs(y),axis=1)/len(x)).tolist(),
                   prefixes=[y[:,:len(x)//p].mean(1).tolist()for p in (2,4,8)],
                   bulkmax=x[i].tolist(),bulkval=(u[i]/len(x)).tolist())
            write(name,d)
        assert d['n']==n
        obs.append(d['split'])
        A=np.array(obs).sum(1)
        Z=np.array(load('mobfaces_'+str(z))['total'])if kw.get('modes',(0,))[0]&128 else targets(z)
        B=A[:,12:].sum(1);C=A[:,4:].sum(1)+Z+counter(z)
        print(name,round(time.perf_counter()-t,2),'bulk',B.mean(0)[2:].round(3),'+-',(B.std(0)/np.sqrt(max(j,1)))[2:].round(3),
              'all',C.mean(0)[1:].round(3),'+-',(C.std(0)/np.sqrt(max(j,1)))[1:].round(3),flush=True)
    return np.array(obs)
