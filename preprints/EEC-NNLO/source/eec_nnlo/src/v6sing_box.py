"""High precision replay of singlet box corners directly from Sobol inputs."""
from v6sing import root,np,json,qmc,box,zs
from v6sing_collect import read
from singlet_box_mc import gluon_first
from mpmath import mp
from singlet_box import kernel
import time,sys
def invariants(v):
    p,j=gluon_first(v.T)
    d=p[:,:,1:]/p[:,:,:1]
    def s(a,b):return p[:,a,0]*p[:,b,0]*((d[:,a]-d[:,b])**2).sum(-1)
    return np.column_stack([s(0,1),s(2,3),2*p[:,2,0],2*p[:,3,0]])
def replay(v,dps=45):
    with mp.workdps(dps):
        x,y,w,a,f=map(mp.mpf,v)
        r=mp.mpf('1.5')
        def trans(v):
            t=2*min(v,1-v)
            return (t**r/2 if v<.5 else 1-t**r/2),r*mp.sqrt(t)
        x,j=trans(x);y,l=trans(y)
        h=min(x*y,(1-x)*(1-y));j*=l*r*mp.sqrt(w)*h
        w=w**r;u=max(0,1-x-y)+w*h;z=1-(1-w)*h/(x*y)
        g=mp.matrix([x,0,0,x])/2
        b=mp.matrix([y,2*y*mp.sqrt(z*(1-z)),0,y*(1-2*z)])/2
        k=mp.matrix([1,0,0,0])-g-b;G=k[1:];U=mp.sqrt(u)
        def axis(q):
            n=U*q[1:]-G*(q[0]-mp.fdot(q[1:],G)/(k[0]+U))
            return n/mp.norm(n)
        n,m=axis(g),axis(b)
        e=mp.matrix([-n[2],0,n[0]])
        delta=mp.pi*a;phi=2*mp.pi*f
        A=mp.sin(delta)
        v=n*mp.cos(delta)+e*(A*mp.cos(phi))
        v[1]=A*mp.sin(phi)
        B=mp.sqrt(1-mp.fdot(v,m)**2)
        j*=mp.pi*A*B/(A+B)
        dot=mp.fdot(G,v)
        q=mp.matrix([k[0]+dot,*list(v*U+G*(1+dot/(U+k[0])))])/2
        p=[q,k-q,g,b]
        coef=j*kernel(p)
        out=[j,coef]+[mp.zero]*10
        for i,t in enumerate(p):
            for h in p[i+1:]:
                z=(1-mp.fdot(t[1:],h[1:])/(t[0]*h[0]))/2
                W=2*t[0]*h[0]*coef
                out[2]+=W*2*z*(1-z)
                for l,z0 in enumerate(zs):
                    z0=mp.mpf(z0)
                    d=mp.log(z*(1-z0)/(z0*(1-z)))**2
                    out[3+l]+=W*mp.exp(-d/2)*(d*d-10*d+15)/(8*mp.sqrt(2*mp.pi)*z0*(1-z0))
        return np.array(out,float)
def scan():
    t=time.monotonic()
    with (root/'data/v6sing_box_replay.jsonl').open('w') as stream:
        for row in read('box'):
            v=qmc.Sobol(5,scramble=True,bits=52,seed=row['seed']).random_base2(row['power'])
            shape=invariants(v)
            risk=np.minimum(np.min(shape[:,:2],axis=1)/1.e-8,np.min(shape[:,2:],axis=1)/1.e-6)
            use=np.flatnonzero(risk<1)
            overlap=np.argsort(risk)[len(use):len(use)+1]
            ids=np.r_[use,overlap]
            low=box(v[ids])
            for i,y in zip(ids,low):
                high=replay(v[i])
                row2=dict(seed=row['seed'],index=int(i),v=v[i].tolist(),kin=shape[i].tolist(),dps=45,
                    role='edge' if i in overlap else 'small',before=y.tolist(),after=high.tolist())
                if risk[i]<.01:
                    extra=replay(v[i],65)
                    row2['extra_scaled_gap']=float(np.max(abs(extra-high)/(1+abs(extra))))
                print(json.dumps(row2),file=stream,flush=True)
                print(round(time.monotonic()-t,3),row['seed'],i,row2['role'],y[1],high[1],max(abs(high-y)/(1+abs(high))),flush=True)
if __name__=='__main__':scan()

def audit_gram():
    covered=read('box_replay');extra=[]
    for row in read('box'):
        v=qmc.Sobol(5,scramble=True,bits=52,seed=row['seed']).random_base2(row['power'])
        p,j=gluon_first(v.T);a,c,x,y=invariants(v).T
        d=(1-a-c)**2-4*a*c;h=(x-c)*(y-c)-a*c
        level=1e-15*j/(np.minimum.reduce([c*c,d*d,h*h])+1e-70)
        selected=set(int(i) for i in np.flatnonzero(level>1e-3))
        done={r['index'] for r in covered if r['seed']==row['seed']}
        for i in sorted(selected-done):
            low=box(v[i:i+1])[0]
            high=replay(v[i])
            extra.append(dict(seed=row['seed'],index=i,level=level[i],difference=(high-low).tolist()))
    print('additional Gram candidates',len(extra))
    print('sum absolute corrections divided by N',np.sum([abs(np.array(q['difference'])) for q in extra],0)/196608)
    (root/'results/v6sing_gram.json').write_text(json.dumps(extra,indent=1)+'\n')
if __name__=='__main__':audit_gram()
