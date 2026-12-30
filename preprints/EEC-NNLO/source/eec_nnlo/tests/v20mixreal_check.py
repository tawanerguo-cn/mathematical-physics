"""Independent original spin sum, full eight-variable phase-space Jacobian and face checks."""
from v20mixreal import *
from v20mixspin import ref
rate=np.array([[2,2,2,1],[2,1,2,1],[1,1,2,1],[2,1,2,1],[2,2,2,1],[2,2,1,1],[2,3,1,1],[1,3,1,1],[2,2,1,1],[2,3,1,1]])
rate=np.vstack((rate,rate[8:10]))
def unpack(z,i,x):
    row=point(z,i,x,long=True)[0]
    f,L,A,B,H,N=row[:6]
    if not f:return
    u,v,c,s=row[6:18].reshape(4,3)
    ph=c+1j*s
    a=np.array([np.sqrt(A),0,*np.sqrt(u)])
    b=np.array([0,np.sqrt(B),*(np.sqrt(v)*ph)])
    S=abs(np.outer(a,b)-np.outer(b,a))**2
    E=S.sum(0)
    k=1 if i<3 else 2 if i<5 else 3
    W=E[0]*E[k]/(2*H**2)
    obs=H*S[0,k]/(E[0]*E[k])
    ext=np.r_[np.log(u/A),np.log(v/B),np.angle(ph[:2])]
    ratio=np.sqrt(u[1]*u[2]*v[1]*v[2])/S[3,4]
    reg=u[0]*v[0]*S[3,4]*np.sqrt(u[1]*u[2]*v[1]*v[2])/H**3
    return ext,row,obs,S.sum()/2,W,ratio,reg
def check(z,i,x):
    ext,row,obs,total,W,ratio,reg=unpack(z,i,x)
    f,L,A,B,H,N=row[:6]
    raw=ref(np.r_[A,B,row[6:18]])
    def chart(v):
        t=x.copy()
        t[:4]*=np.exp(v[1:5]);t[4]+=v[5];t[5:]+=v[6:]/(2*np.pi)
        o=unpack(z+v[0],i,t)[0]-ext
        o[6:]=np.angle(np.exp(1j*o[6:]))
        return o

    h=1.6e-5
    J=np.array([(8*(chart(g)-chart(-g))+(chart(-2*g)-chart(2*g)))/(12*h)for g in h*np.eye(8)])
    m=2 if i in (0,2)else 4
    calc=m*abs(np.linalg.det(J))*ratio*W
    return dict(angle=abs(obs-z),mass=abs(total/H-1),tree=abs(raw-N)/(1+abs(N)),
                reg=abs(L+np.log(x[:4])@rate[i]-np.log(reg)),jacobian=abs(calc/(row[-2]*row[-1])-1))
def run():
    rng=np.random.default_rng(39277);all=[]
    for z in [.25,.5,.75]:
        for i in range(12):
            pick=[]
            candidates=rng.uniform(.04,.96,(2048,7))
            rows=point(z,i,candidates,long=True)
            for x in candidates[rows[:,-1]>.035]:
                if np.all(x>.025):
                    pick.append(check(z,i,x))
                    if len(pick)==2:break
            assert len(pick)==2,(z,i)
            all.extend(pick)
    errors={k:float(max(t[k]for t in all))for k in all[0]}
    print(errors,flush=True)
    assert errors['jacobian']<5e-7 and max(e for k,e in errors.items()if k!='jacobian')<1e-9
    face=[];q=qmc.Sobol(7,scramble=True,seed=723).random_base2(9)

    for i,j in [(7,0),(7,1),(6,1),(9,1),(11,1)]:
        u=q.copy();u[:,j]=1e-32
        a=point(.5,i,u,long=True)
        u[:,2]=1e-32
        b=point(.5,i,u,long=True)
        b[:,0]*=1-q[:,2]+q[:,2]**2/2
        e=float(np.max(abs(a[:,:2]-b[:,:2])/(1+abs(a[:,:2]))))
        print(i,j,e,flush=True)
        assert e<1e-9
        face.append(dict(chart=i,axis=j,n=len(q),error=e))
    return dict(count=len(all),maximum=errors,photon_faces=face)
if __name__=='__main__':
    data=run()
    (ROOT/'results/v20mixreal_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
