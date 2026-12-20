"""Independent full-antenna evaluation of the outer soft-direction cones in D5."""
from mpmath import mp
from v7ds_check import P,J,mdot,v5ad4,ROOT,ref,event,stable_probe
from v8ds_check import make
import json

from v6ds_check import boost
def proj345(prog):
    n=mp.matrix([5,12])/13
    rot=lambda e:mp.matrix([-e[1],e[0]])
    pts=[];cfg=[]
    for H in [2,4,6]:
      for L in [2,4,6,8]:
        h=mp.mpf(10)**-H
        U=mp.mpf(10)**-L
        c=mp.mpf('.02')
        lam=mp.mpf('.002')*c
        x=mp.mpf('.37')
        b=c*h
        g=c*P+b*J+mp.matrix([0,*(n*mp.sqrt(b*c)),0])
        r=rot(n)
        e0=mp.matrix([8,-15])/17
        cuts=[]
        for i in range(4):
            R=mp.sqrt(h)*(n+mp.sqrt(U)*r)
            e=e0
            for j in range(4):
                p,q=make(x,R,mp.sqrt(h*U),e),make(1-x,R,-mp.sqrt(h*U),e)
                p[0]=-p[0];q[0]=-q[0]
                Q=[P,J,lam*p,lam*q,g]
                cuts.append(min(mdot(l,q1) for i,l in enumerate(Q) for k0,q1 in enumerate(Q[:i]) if (i,k0)!=(3,2))/(lam**2*h*U))
                pts.append(boost(Q))
                e=rot(e)
            r=rot(r)
        cfg.append((H,L,b*c*lam**3*h,U,min(cuts)))
    out=[]
    obs=ref.evaluate(prog,pts,2)
    for i,(H,L,w,U,cut) in enumerate(cfg):
        raw=[w*(a-s-d) for a,s,d in obs[16*i:16*i+16]]
        out.append([H,L,*map(float,(cut,U**2*raw[0],U**2*sum(raw[:4])/4,U*sum(raw)/16))])
    return dict(columns=["H","L","next_over_34","hU2_raw","hU2_four","hU_sixteen"],rows=out)

def ray(prog):
    rows=[];pts=[];cfg=[]
    n=mp.matrix([5,12])/13
    e0=mp.matrix([8,-15])/17
    rot=lambda e:mp.matrix([-e[1],e[0]])
    for role in ['ordered','slow','transition','smallX','smallU','234edge','134','345','inside']:
        for k in [2,3,4,5,6,7]:
            h=mp.mpf(10)**(-k)
            c=mp.mpf('.02')
            rho=mp.mpf('.002')
            lam=c*rho
            U=mp.mpf('.19')
            if role=='smallU':U=mp.mpf('.004')
            if role=='234edge':U=1-h
            x=mp.mpf('.37') if role!='smallX' else 5*h*U
            if role=='slow':t=mp.mpf('.025')
            elif role=='transition':
                def err(T):return mp.sqrt(T/rho)*T/(T+c*x)-mp.sqrt(h*U*x/(1-x))
                lo,hi=0,1
                for i in range(140):
                    w=mp.mpf(lo+hi)/2
                    if err(w)<0:lo=w
                    else:hi=w
                t=(lo+hi)/2
            else:t=mp.mpf(8)
            b=t*lam
            R=mp.matrix([3,4])/5*mp.sqrt(h*(1-U))
            pside=role in ('134','345','inside')
            if role=='inside':b=c*h*mp.mpf('.0001')
            if role=='345':
                b=c*h
                U=h
            cuts=[]
            for s in [1,-1]:
                if role=='345':
                    # Approach the gluon, not the opposite azimuth.
                    R=mp.sqrt(h)*(s*n+mp.sqrt(U)*rot(n))
                e=e0
                for j in range(4):
                    p,q=make(x,R,mp.sqrt(h*U),e),make(1-x,R,-mp.sqrt(h*U),e)
                    if pside:p[0]=-p[0];q[0]=-q[0]
                    g=c*P+b*J+mp.matrix([0,*(s*n*mp.sqrt(b*c)),0])
                    Q=[P,J,lam*p,lam*q,g]
                    cuts.append(min(mdot(l,r) for i,l in enumerate(Q) for k0,r in enumerate(Q[:i]) if (i,k0)!=(3,2))/(lam**2*h*U))
                    pts.append(event(lam,b,c,s*n,p,q))
                    e=rot(e)
            cfg.append((role,k,b,c,lam,h,U,x,min(cuts)))
    obs=ref.evaluate(prog,pts,2)
    for i,(role,k,b,c,lam,h,U,x,cut) in enumerate(cfg):
        raw=[b*c*lam**3*(a-s-d) for a,s,d in obs[8*i:8*i+8]]
        rows.append([role,k,*map(float,[U,x,b/lam,cut,h*raw[0],h*sum(raw[:4])/4,h*sum(raw)/8])])
    return dict(columns=['cone','minus_log10_h','U','x','t','next_over_34','h_raw','h_mean4','h_mean8'],rows=rows)

def boundary(prog):
    n=mp.matrix([5,12])/13
    rot=lambda e:mp.matrix([-e[1],e[0]])
    pts=[];cfg=[]
    c=mp.mpf('.02')
    rho=mp.mpf('.002')
    lam=rho*c
    x=mp.mpf('.37')
    b=8*lam
    tau=b/c
    for H in (4,6,8):
        h=mp.mpf(10)**-H
        for d in map(mp.mpf,('0','.4','.75','1.25','2','5')):
            U=1-tau*h*d*d
            e=mp.matrix([8,-15])/17
            for i in range(64):
                theta=2*mp.pi*(i+mp.mpf('.5'))/64
                R=mp.sqrt(tau)*h*d*(mp.cos(theta)*n+mp.sin(theta)*rot(n))
                p,q=make(x,R,mp.sqrt(h*U),e),make(1-x,R,-mp.sqrt(h*U),e)
                pts.append(event(lam,b,c,n,p,q))
            cfg.append((H,float(d),h*h*b*c*lam**3))
    obs=ref.evaluate(prog,pts,2)
    out=[]
    for i,(H,d,w) in enumerate(cfg):
        raw=[w*(a-s-t) for a,s,t in obs[64*i:64*i+64]]
        mean=sum(raw)/64
        if d==0:base=mean
        out.append([H,d,*map(float,(mean,mean/base,raw[0]/base))])
    from v6ds import linear
    A=1+lam
    B=c*A
    S=A+B+b
    L=linear(A,B,b,lam/A)
    W=sum(u/S*(1-u*S/((u+v)*(u+w))) for u,v,w in [(A,B,b),(B,A,b),(b,A,B)])
    center=b/(4*A)*S**2*(x*x+(1-x)**2)*L*W
    return dict(center=float(center),columns=["H","d","mean64","ratio_to_center64","first_to_center64"],rows=out)

def run():
    old=v5ad4.WORK
    try:
        with mp.workdps(90):
            v5ad4.WORK=ROOT/'build/d9'
            ref.build(True)
            prog=stable_probe()
            out=ray(prog)
            out["proj345"]=proj345(prog)
            out["boundary"]=boundary(prog)
            return out
    finally:v5ad4.WORK=old

if __name__=='__main__':
    out=run()
    (ROOT/'results/v9ds_check.json').write_text(json.dumps(out,indent=2)+'\n')
    for r in out['rows']:print(r[0],r[1],*('%10.5g'%a for a in r[5:]))
