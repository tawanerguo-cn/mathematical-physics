"""Archive the original tail mechanisms and independent t=0 controls."""
from v20np5b import np,point,direct,pivot,fresh,root
from v20np5b_qpair import qmc,points
from v20np5 import unit,reference
import json
def tails():
    u=qmc.Sobol(8,scramble=True,bits=48,seed=333567).random_base2(13)[2220:2221]
    x=direct(u,powers=(1.6,1.4,2.,1.6,1.3))
    p=point(x,full=True,tol=.1)[0]
    q=point(x,full=True,tol=1.e-6)[0]
    a=qmc.Sobol(5,seed=220747).random_base2(15)[10042:10043]
    b=unit(.5,a,orient=1,wide=True).sum(1)[0]
    c=points(.5,a,orientation=1,wide=True)[0]
    def control(v):
        return ((v[:,1]+np.array([16.,21.,14.5])*(v[:,0]-reference()[0][:,0]))/32768).tolist()
    return dict(B=dict(seed=333567,index=2220,x=x[0].tolist(),raw=float(p[12]*x[0,-1]),
                       strict=float(q[12]*x[0,-1]),estimated_dot_error=float(q[13]*x[0,-1])),
                Qpair=dict(seed=220747,index=10042,unit=a[0].tolist(),
                           per_rep_old=control(b),per_rep_conditional=control(c)))
def triple():
    rows=[]
    for r in range(8):
        seed=522755+r*2011;u=qmc.Sobol(8,bits=48,seed=seed).random_base2(13)
        x=pivot(u,powers=(1.4,1.4,1.1,1.25,1.8),orientation=r%2,options=fresh[fresh[:,0]>0],spread=1.1)
        y=point(x,full=2,mode=3,power=0,spin=2)
        J=x[:,-1]*u[:,3]/1.1
        a=y[:,20]*J
        b=(y[:,6:9].sum(1)-y[:,9:12].sum(1)*(x[:,9]<1))*J
        v=np.c_[a,y[:,19]*J,b,y[:,9:12].sum(1)*J*u[:,4]/1.25]
        rows.append(dict(seed=seed,mean=v.mean(0).tolist()))
    v=np.array([r['mean'] for r in rows])
    return dict(columns=['same_null','raw_transport','2tri_pole','2J0'],rows=rows,mean=v.mean(0).tolist(),
                se=(v.std(0,ddof=1)/len(rows)**.5).tolist())
if __name__=='__main__':
    d=dict(tails=tails(),triple_reference=triple())
    (root/'results/v20np5b_diagnostics.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print(d['tails'],d['triple_reference']['mean'],d['triple_reference']['se'])
