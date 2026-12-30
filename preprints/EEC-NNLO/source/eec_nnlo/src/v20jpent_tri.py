"""Pinched triangle kernels. E=7 or 14, i=pinched position, det in reversed labelling."""
from v20rvjet_aan import *
import v20jpent_boxinput as m
tau=s.Symbol('Taux')
def convert(a):
    x,y=s.cancel(a).as_numer_denom()
    def pol(h):return P([Q(str(c))for c in reversed(s.Poly(h,m.b).all_coeffs())])
    return R(pol(x),pol(y))
@lru_cache(None)
def direct(E,i):
    p,q,f,x,y,r=m.p,m.q,m.f,m.x,m.y,m.r
    L0=m.a1+m.a2+m.a3;L1=m.a2+m.a3;L2=m.a3
    repl={m.V1:-p*L0-f*L2-y*tau,m.V2:-q*L0-f*L1-r*tau,
          m.V3:-x*L0-y*L1-r*L2}
    if i==0:
        # Shift the origin from q0 to q1. The first soft momentum flows through all survivors.
        repl[m.V1]=-p-f*L2-y*tau;repl[m.V2]=-q-f*L1-r*tau
        repl[m.V3]=-x-y*L1-r*L2
    return m.div(E)[1][i].subs(repl,simultaneous=True).subs(m.al[i],0)
@lru_cache(None)
def terms(E,i,det):
    cut=m.source(det)[1][i]
    if i==2:cut=s.cancel(cut/(m.a0+m.f*m.a1))
    pair=direct(E,i),-m.primitive(E,det)*cut
    out=[]
    for g,J in enumerate(pair):
        for ex,val in s.Poly(J,m.p,m.q,m.f,m.x,m.y,m.r,m.v,*m.al,tau).terms():
            p,q,f,x,y,r,v,*rest=ex
            nu=tuple(rest[:i]+rest[i+1:-1]);eta=rest[-1]
            assert rest[i]==0 and eta<=1
            out.append(((p,q,f-1,x,y,r,v-int(E==14),g),nu,eta,convert(val)))
    return out
def dimension(g):
    return -b/(4*b-2) if g else R(1)
@lru_cache(None)
def shifted_gauss(i,j,g):
    H=base(0);Z=shift(base(1),c=b)
    a=-3*b;p=3*b
    for n in [i,j]:
        for k in range(n):
            Y=mix(H,shift(mix(Z,shift(Z,U,-1),shift(H,U,-p)),c=1/(1+b-a)))
            Z=shift(mix(H,shift(Y,c=-1)),c=a-1)
            H=Y;a-=1
        a,p=p,a
    return mix(H,shift(Z,c=1/b)) if g else H
@lru_cache(None)
def angles(det,q,p,r,y,g):
    if not g and not det:
        return [((0,0,i,j,0),0,G,v)for (i,j,G),v in aligned(q,p,r,y).items()]
    out={}
    if not det:
        for k in range(p+1):
            d=q+k
            for z in range(d//2+1):
                even=prod(((2*i+1)/(2+2*b-2*g+2*i)for i in range(z)),start=R(1))
                mult=sign(k)*comb(p,k)*comb(d,2*z)*4**z*even
                a=d-2*z
                for i in range(a+1):
                    w,G=beta((r+2+i+z-g,4),(y+2+a-i+z-g,4))
                    put(out,((0,0,i+z,a-i+z,0),0,G),w*mult*comb(a,i))
    else:
        if det==2:r,y,q,p=y,r,p,q
        for i in range(y+1):
            for k in range(p+1):
                A=r+1+i;C=q+k
                val,G=beta((1+A-g,4),(1+C-g,-2))
                val*=sign(i+k)*comb(y,i)*comb(p,k)
                for (ds,j),u in shifted_gauss(A,C,g).items():
                    put(out,(ds,j,G),u*val)
    return [(*k,v)for k,v in out.items()if v]
def basepow(det,powers):
    p,q,f,x,y,r,v,g=powers;j=int(det!=0)
    a=r+int(det!=2);d=y+int(det!=1);c=x+j
    return (1+p+q+c-2*g,1+f+a+d+v-2*g,-g,c-g,-2-a-d-c-v+2*g)
@lru_cache(None)
def cut2(nu,eta,g):
    n,l,j=nu
    A=1-eta+g
    i=2+n+l-A-(1+eta)+g
    # At i=2 the IBP numerator a0+f*a1=s(1-t lambda) was removed in terms().
    h=1+j-A
    r,G=gamma(((A,-1),(i,1),(h,1)),((i+h,2),))
    L=mix(*(shift(rational(l+k,A-g,1+eta)[1],c=sign(k)*comb(n,k))for k in range(n+1)))
    return r,G,L
def second(E,subset=(0,1,2)):
    out=defaultdict(dict);n,Gn=norm()
    for det in subset:
        j=int(det!=0);K=2 if j else 1
        tab=out['six',(3,-3)if j else None,(2,5,1,1+3*j,-8)]
        for pw,nu,eta,val in terms(E,2,det):
            p,q,f,x,y,r,v,g=pw
            h,H,L=cut2(nu,eta,g)
            base=basepow(det,pw)
            pref=val*h*n*dimension(g)
            for ds,i,G,t in angles(det,q,p,r,y,g):
                P=add(base,ds);GG=combine(Gn,H,G)
                for (dl,z),a in L.items():
                    put(tab,(add(P,dl),z*K+i,GG),pref*t*a)
    return out
def write(E,suffix,out):
    path=results/f'v20jpent_{E}_{suffix}.json'
    path.write_text(json.dumps({j:str(k)for j,k in out.items()},indent=2)+'\n',encoding='utf8')
    print(E,suffix,{j:float(k)for j,k in out.items()},flush=True)
if __name__=='__main__':
    for E in (14,7):
        t=time.time()
        tab=second(E)
        write(E,'cut2',finish(tab,True))
        print('time',time.time()-t,flush=True)

