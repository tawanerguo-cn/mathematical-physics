"""Canonical Fuchs and Euler IBP computation of the FFf K3q;3 coefficient."""
from v20rvjet_lambda import *
from v20rvjet_cont import three
from v20rvjet_ecalc import raw03715
from v20rvjet_scalar import rows,lower
from v20rvjet_line import eligible
from v20rvjet_rotate import standard
from v20rvjet_mixed import sample
from v20input import results
import json,time,sys
@lru_cache(None)
def aligned(q,r,x,y):
    # Angular factor for the 01 reference/measurement when q,r >=0.
    out={};h=1+b
    for k in range(r+1):
        d=q+k
        for z in range(d//2+1):
            even=prod(((2*i+1)/(2*h+2*i)for i in range(z)),start=R(1))
            g=sign(k)*comb(r,k)*comb(d,2*z)*4**z*even
            a=d-2*z
            for i in range(a+1):
                w,G=beta((x+2+i+z,4),(y+2+a-i+z,4))
                put(out,(i+z,a-i+z,G),w*g*comb(a,i))
    return out

def attach(table,kind,core,X,w,pp,qq,weight,gg,J):
    p,q,r=core;x,y,z=X
    assert min(x,y,q,r)>=0
    shift=sum(X)-w-1
    for det in range(3):
        j=int(det!=0)
        L=2+x+y-w+2-j+p
        R1=2+z+j+q+r
        powers=(R1-1,L-1,0,z+j,-5-shift)
        slopes=(3,-3)if j else None
        key=(kind,slopes,(2+qq,5+pp,1,1+3*j,-8))
        entries=table[key]
        if not j:
            for (i,v,G),B in aligned(q,r,x,y).items():
                ex=add(powers,(0,0,i,v,0))
                for (delta,h),coeff in J.items():
                    put(entries,(add(ex,delta),h,combine(G,gg)),coeff*weight*B)
        else:
            xx,yy,aa,dd=(x,y,q,r)if det==1 else(y,x,r,q)
            for i in range(yy+1):
                for k in range(dd+1):
                    A=xx+1+i;C=aa+k
                    v,G=beta((1+A,4),(1+C,-2))
                    u=v*weight*sign(i+k)*comb(yy,i)*comb(dd,k)
                    for (delta,h),coeff in J.items():
                        for (du,l),op in cont(A,C).items():
                            put(entries,(add(add(powers,delta),du),2*h+l,combine(G,gg)),coeff*op*u)
def eik():
    T=defaultdict(dict)
    n,Gn=norm()
    for (core,X,w,A,l,m),poly0 in raw03715():
        val=sum(c*(4+2*b)**i for i,c in enumerate(poly0.coeffs()))
        g,G=gamma(((A,-1),(1-A,1),(l+m-A,1)),((1+l+m-2*A,2),))
        attach(T,'six',core,X,w,0,0,val*g*n,combine(G,Gn),lam(A,l,m))
    return T
def basic(scheme,only=None):
    T=defaultdict(dict)
    n,Gn=norm()
    for color,E,N,raw in rows():
        if color!='FFf' or N==(0,3,7,15):continue
        if only and N!=only:continue
        if scheme=='line':
            if not eligible(E,N):continue
        elif not standard(E,N)or eligible(E,N):continue
        for (core,k,X,Z,A,nu,eta),d,wgt in lower(E,N,raw):
            val=wgt*(4+2*b)**d
            if scheme=='line':
                tail=(((1+nu[1],0),)if len(nu)==3 else ())
                i=1+nu[0]-A-len(eta)-sum(eta)
                j=1+nu[-1]-A
                z=1+nu[1]if len(nu)==3 else 0
                g,G=gamma(((A,-1),(i,1),(j,1))+tail,((i+j+z,2),))
                pair=int(N[-1]==3)
                core=(core[0]-pair*A,*core[1:])
                attach(T,'plain',core,X,Z[-1],pair,0,val*g*n,combine(G,Gn),base(0))
            else:
                assert N in ((0,3,7),(0,1,7))
                if N==(0,1,7):core=core[::-1];X=X[::-1];Z=Z[::-1];nu=nu[::-1]
                i=1+nu[0]-A
                l,m=nu[1]+1,nu[2]+1
                g,G=gamma(((A,-1),(i,1),(l+m-A,1)),((i+l+m-A,2),))
                attach(T,'lambda',core,X,Z[-1],0,0,val*g*n,combine(G,Gn),lam_scalar(A,l,m))
    return T
def line():return basic('line')
def rotate():return basic('rotate')
def mixed():
    from v20rvjet_mixed import packed
    T=defaultdict(dict)
    n,Gn=norm()
    for (col,connected,m),key,weight in packed():
        core,k,X,Z,A,nu,eta=key
        i=1+nu[0]-A
        j=1+nu[1]-A
        g,G=gamma(((A,-1),(i,1),(j,1)),((i+j,2),))
        val=g*n*sum(c*(4+2*b)**i for i,c in enumerate(weight.coeffs()))
        gg=combine(G,Gn)
        if k==0:
            p,q,r=core;p-=A
            x,y,z=X
            for det in range(3):
                v=3*int(det==1);w=3*int(det==2)
                if (q>=0 and not v) or (r>=0 and not w):continue
                F,H=gamma(((1,1),(1+q,1-v),(1+r,1-w),(-q-r-1,v+w-1)),((-q,v),(-r,w),(2+q+r,2-v-w)))
                X1=2+x+p+q+int(det!=2)
                Y1=2+y+p+r+int(det!=1)
                R1=2+z+q+r+int(det!=0)
                assert Z[0]==0
                ex=(X1+R1-1-Z[1],Y1-1,R1-1,X1-1,-Z[2])
                put(T['plain',None,(5,3,2,3,0)],(ex,0,combine(gg,H)),F*val)
            continue
        p,q,r,a,bb,c,x,y,z,w=sample(key,m)
        for det in range(3):
            j=int(det!=0)
            A0=2+x+y-w+2-j+p
            B0=2+z+j+q+r
            M=z+j
            ex=(B0-1,A0-1,0,M,-5)
            if not j:
                if r>=0 and not c:terms=(q,bb,r,x+1,3,y+1,3)
                else:terms=(r,c,q,y+1,3,x+1,3)
            else:
                xx,yy,qq,rr,jj,kk=(x,y,q,r,bb,c)if det==1 else(y,x,r,q,c,bb)
                if yy>=0:terms=(xx+1,3,yy,qq,jj-3,rr,kk)
                else:terms=(qq,jj-3,rr,xx+1,3,yy,0)
            i,ii,t,S,ss,v,vv=terms
            slope=(ii,vv,ss)
            key2='plain',slope,(2+bb+c,5+a,1,1+3*j,-8)
            for z0 in range(t+1):
                ang=three(slope,i+z0,v,S)
                for (du,l),op in ang.items():
                    put(T[key2],(add(ex,du),l,gg),val*op*sign(z0)*comb(t,z0))
    return T
def run(name):
    st=time.time()
    T=globals()[name]()
    print(name,'input',[(k,len(v))for k,v in T.items()],time.time()-st,flush=True)
    y=finish(T,True)
    for j,k in y.items():print(j,k,k.evalf(21),flush=True)
    print('time',time.time()-st,flush=True)
    (results/('v20rvjet_exact_'+name+'.json')).write_text(json.dumps({j:str(k)for j,k in y.items()},indent=2)+'\n',encoding='utf8')
    return y
if __name__=='__main__':
    for name in sys.argv[1:]or ['line','rotate','mixed','eik']:
        if name not in ('line','rotate','mixed','eik'):raise ValueError(name)
        run(name)
