"""Primary-line real moment after analytic secondary and recoil angle integrations."""
from v20cmab_spin import *
from time import perf_counter
import sys

def apply(G,f,j,mass=None):
    if hasattr(G,'integer_orders'):
        h=G.integer_orders[j]
        G.poles=[m<0 for m in h]
        G.plus=[i for i,(a,b)in enumerate(zip(h,G.mass))if a<0 and not b]
    if hasattr(G,'filter'):
        G.cuts=(0,)*G.d
        ans=[integrate(G,f,mass)]
        for i in range(G.d):
            G.cuts=tuple(G.filter*int(i==j)for j in range(G.d))
            ans.append(integrate(G,f,mass)-ans[0])
        return np.array(ans)
    return integrate(G,f,mass)

def primary(G,dep=8):
    e=G.rate
    (g,d),(r,o),(t,s),(h,q)=G.y
    a,b,A,B,X,Y,delta,W,m=kinematics(G.y)
    Z=W*m/(A*B);oneZ=delta/(A*B)
    u=m*h
    au=A+u;bu=B+u
    L26=u+B*(h+q*oneZ);L53=u+A*(h+q*oneZ)
    L54=h+q*(B+W+A*oneZ)
    hi=h+q*(A+B+W);lo=h+q*W
    D4=h*hi+q*W
    D3=au*h*a;D6=bu*h*b
    M3=(au+h*a)/2;M6=(bu+h*b)/2;M4=(hi+lo)/2
    C36=(h*a*bu+h*b*au+q*q*m*W)/2;C34=(h*a*hi+au*lo+q*q*m*W)/2
    vals=dict(am=a,bm=b,au=au,bu=bu,A=A,B=B,m=m,W=W,y=Y,c26=A*L26,c53=B*L53,gram=t*t*d*d,d4=D4)
    den=ppden()
    s0={k:v/prod(vals[l]for l in den[k])for k,v in G.col('P')}
    def phi(k,v,n=0):return mother(v,n,e[k],dep)
    J36=D3*D6/C36**2;J34=D3*D4/C34**2
    f=phi('S3',D3/M3**2)/M3
    j=log(L53**2/D3,e['L53'])
    C=(s0['ppconst']+s0['ppZ']*log(Z,e['Z'])+s0['ppS3']*f+s0['ppS6']*phi('S6',D6/M6**2)/M6
       +s0['ppL53']*j+s0['ppL26']*log(L26**2/D6,e['L26'])+s0['ppJ3161']*phi('J36',J36)/C36)
    n0=(s0['pgJ3141']+(s0['pgJ3142']*M3+s0['pgJ3241']*M4)/C34)/C34
    n1=2*(s0['pgJ3142']*(M3-C34*M4/D4)+s0['pgJ3241']*(M4-C34*M3/D3))/C34**2
    # (chi*f-1)/(2*(1-chi)) = (chi*f1-1)/2.
    P=(s0['pgconst']+s0['pgS3']*f+s0['pgS4']*phi('S4',D4/M4**2)/M4
       +s0['pgL53']*j+s0['pgL54']*log(L54**2/D4,e['L54'])
       +n0*phi('J34',J34)+n1*(J34*phi('J34',J34,1)-1)/2)
    jac=t**3*d*d*W*delta/(8*X*Y*h)
    return [apply(G,jac*C,0,u),apply(G,2*jac*P,1,u)]
@lru_cache(None)
def ppden():return json.loads((RDIR/'P_den.json').read_text())

def angle(G,kind,dep):
    Q=kind=='q'
    e=G.rate
    (g,d),(r,o),(t,s),(l,h)=G.y
    if not Q:l,h=h,l
    a,b,A,B,X,Y,delta,S,u=kinematics(G.y)
    md=u+(B+l*A)/2;me=md+h*(A+S/2)
    dd=u*(b+l*X);de=u+h*A
    co=u*u+u*(B+l*A)+(B*B+(l*A)**2)/2+l*delta+h*A*md+h*S*b/2
    def phi(k,v,n):return mother(v,n,e[k],dep)
    out={'const':1,'L24':log(a*a/de,e['L24']),'L26':log(b*b/dd,e['L26']),
         'J4161':phi('J4161',dd*de/co**2,0)/co,
         'S6':phi('S6',dd/md**2,3 if Q else 2)/md**(7 if Q else 5),
         'S4':phi('S4',de/me**2,2 if Q else 0)/me**(5 if Q else 1)}
    if not Q:
        cs=dd+h*A*md+h*S*(u+l*A)/2
        chi=dd*de/cs**2
        df=phi('J3141',chi,1)
        out.update(L23=log((u+l*A)**2/dd,e['L23']),L27=log((b+h*X)**2/de,e['L27']),
                   J3141=phi('J3141',chi,0)/cs,J3142=me/(cs*de)+df*((md-me*dd/cs)/cs**2),
                   J3241=df*((me-md*de/cs)/cs**2))
    return out
def tensors(G,kind,dep=8):
    P,ps,ss=spin(G)
    (g,d),(r,o),(t,s),(l,h)=G.y
    H=angle(G,kind,dep)
    mix=0
    same=0
    for name,v in ps.items():
        T=0;B0=0
        for k,a in G.col(kind+'_'+name):
            if k=='B0':B0=a
            else:T=T+a*H[k]
        if kind=='q':
            if name in ss:same=same+T*ss[name]
            T=T*h+(2*h-h*h/2-.5)*B0
        mix=mix+T*v
    return mix,same
def mixed(G,kind,dep=8):
    if dep<0:
        G.plus=[i for i,v in enumerate(G.M)if v==(0,0,0,1)and not G.bits[-1]]
        dep=-dep
    mix,same=tensors(G,kind,dep)
    (g,d),(r,o),(t,s),(l,h)=G.y
    jac=t*d*d/(8*g)
    out=[apply(G,jac*2*mix,0)]
    if kind=='q':out.append(apply(G,jac*same,1))
    return out
def sample(kind,n,scale=1,power=1,limit=None,dep=8):
    st=perf_counter()
    rows=[]
    for i,z in enumerate(charts(kind)[:limit]):
        G=Grid(z,n,scale,power)
        a=primary(G,dep)if kind=='P' else mixed(G,kind,dep)
        if not np.isfinite(a).all():raise ArithmeticError((kind,i))
        rows.append(a)
    v=np.array(rows)
    print(kind,n,len(v),round(perf_counter()-st,2),np.max(abs(v)),v.sum(0)[:,-5:],flush=True)
    return v
if __name__=='__main__':
    from v20rfguard import guard
    guard(920)
    for kind in sys.argv[1]:sample(kind,int(sys.argv[2]),limit=int(sys.argv[3])if len(sys.argv)>3 else None)




