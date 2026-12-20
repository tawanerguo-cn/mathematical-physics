"""Independent transverse-cutoff, kernel and endpoint checks."""
from itertools import combinations,permutations
import json,cmath,math
from v20np5b import compare,point,np,root

def metric(chart,t,u,theta,phi):
    D=np.ones((5,5))
    x=cmath.rect(np.sqrt(t),theta)
    y=cmath.rect(np.sqrt(u*(t if chart else 1)),phi+(theta if chart else 0))
    y+=1 if chart==0 else 0 if chart==1 else x
    z={0:0,1:1,3:x,4:y}
    np.fill_diagonal(D,0)
    for a,b in combinations(z,2):D[a,b]=D[b,a]=abs(z[a]-z[b])**2
    return D

def gate(q):
    return 1 if q<=1 else 0 if q>=2 else (2-q)**2*(2*q-1)

def permutation_logs(row,eps=1.e-16,mode=3):
    """Apply all 120 relabelings to a small nonzero angular distance.
    Independently reconstruct the spherical nearest-root weights, both
    triangular partitions and the least of the two new radial coordinates."""
    chart,i,j,m=map(int,row[:4]);e=np.asarray(row[4:9]);t,u,theta,phi=row[9:]
    D=metric(chart,t or eps,u or eps,theta,phi)
    S=e[:,None]*D*e[None,:]
    tri={r:S[r[0],r[1]]*S[r[1],r[2]]*S[r[2],r[0]] for r in combinations(range(5),3)}
    high=max(tri.values())
    old={r:gate(high/v) for r,v in tri.items()}
    have=[l for l in range(5) if l!=i and l!=j and m&(1<<l)]
    new={}
    for l in have:
        a=e[l]*D[i,l]*D[j,l]/(D[l]@np.array([e[k] if m&(1<<k) else 0 for k in range(5)]))
        if mode==4:a=e[l]*math.sqrt(D[i,l]*D[j,l])
        new[tuple(sorted((i,j,l)))]=a
    so,sn=sum(old.values()),sum(new.values())
    check=np.zeros((2,2))
    for a,b,c,x,y in permutations(range(5)):
        r=tuple(sorted((a,b,c)))
        rho=np.array([old[r]/so,new.get(r,0.)/sn])/12
        if not rho.any():continue
        # Scale d[a,b], d[a,c], d[b,c] and all d[c,v] to one.
        C=math.sqrt(D[a,b]/(D[b,c]*D[a,c]))
        f=1/(C*D[c,x]);g=1/(C*D[c,y])
        t0=D[x,a]*f/(C*D[a,c]);t1=D[x,b]*f/(C*D[b,c])
        u0=D[y,a]*g/(C*D[a,c]);u1=D[y,b]*g/(C*D[b,c])
        edge=D[x,y]*f*g
        A=1+t0+t1;B=1+u0+u1
        X=np.array([t0,t1,1])*1.5/A;Y=np.array([u0,u1,1])*1.5/B
        split=gate(8*(3*edge/(A*B))/min(X.min(),Y.min()))
        def nearest(v,k):return gate(v[k]/min(v))/sum(gate(a/min(v)) for a in v)
        wx=nearest(X,0)
        r=u0/t0
        for w,U in ((6*(1-split)*wx*nearest(Y,1),u1),
                    (6*(1-split)*wx*nearest(Y,0)*gate(r)/(gate(r)+gate(1/r)),r),
                    (3*split*wx,edge/t0)):
            if w:
                check[0]+=w*rho
                check[1]+=w*rho*math.log(min(t0,U)/eps)
    return check

def checks(color=2):
    rng=np.random.default_rng(771315)
    rows=[];surfaces=[]
    for chart in range(3):
        for t,u in ((.16,.14),(.38,0),(0,.24),(0,0)):
            for m in (7,15,23,31):
                for i,j in combinations(range(3),2):
                    e=[1,.94,1.1,.36,.28]
                    row=[chart,i,j,m,*e,t,u,1.73,2.21]
                    rows.append(row)
                    if (t==0)^(u==0):
                        a=rng.uniform(.4,1.5,5)
                        surfaces.append([chart,i,j,m,*a,t,u,*rng.uniform(.15,6,size=2)])
    data=compare(rows,color=color)
    err=abs(data[:,0]*data[:,2]-data[:,1])/(1+abs(data[:,1]))
    if not (np.all(data[:,2]>0) and np.max(err)<1.e-9):raise ArithmeticError(('kernel',np.argmax(err),np.max(err)))
    rr=[]
    for mode in (3,4):
        d=compare(surfaces,mode,color=color)
        p=np.array([permutation_logs(r,mode=mode) for r in surfaces])
        diff=p[:,1,:]-d[:,4:6]
        rr.append(dict(mode=mode,points=len(d),norm=float(np.max(abs(p[:,0,:]-1))),log=float(np.max(abs(diff)))))
        if rr[-1]['norm']>1.e-11 or rr[-1]['log']>1.e-5:raise ArithmeticError(('transport',rr[-1],np.unravel_index(np.argmax(abs(diff)),diff.shape)))
    near=[]
    for chart in range(3):
        for t,u in ((1e-7,.08),(.16,1e-7),(1e-7,1e-7)):
            x=np.array([[chart,i,j,*[-1 if k not in (i,j) else 1 for k in range(3)],
                         .22,.18,t,u,1.73,2.21,.42,1,1,1] for i,j in combinations(range(3),2)])
            y=point(x,full=True,spin=2,mode=3,power=0,tol=1.e-8,color=color)
            near.append(dict(chart=chart,t=t,u=u,max=float(max(abs(y[:,12]))),error=float(max(y[:,13]))))
    return dict(color=color,points=len(rows),kernel=float(max(err)),transport=rr,near=near)
if __name__=='__main__':
    for c in (2,1):
        d=checks(c)
        name='v20np5b_check' if c==2 else 'v20np5b_ffa_check'
        (root/f'results/{name}.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
        print(c,d['kernel'],d['transport'])
