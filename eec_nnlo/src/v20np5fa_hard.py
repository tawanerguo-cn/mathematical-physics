"""Harder-angle-first energy order, including exact angular support and ray evaluations."""
from itertools import combinations
from mpmath import mp
from v20np5fa_ray import Ray
from v20np5fa_raycheck import spin5,direct
from v20np5fa_order import charts
from v20np5fa_kernels import save

def scalars(c,r,s,x,y,phi,psi):
    m,n,k,i,j,t,h,_,cut=map(int,c[:9])
    p=[mp.zero]*5;q=[mp.zero]*5;e=[mp.zero]*5
    p[m]=q[n]=p[k]=q[k]=e[k]=mp.one
    def line(idx,l,u,a,b):
        p[idx]=a*p[l]+b*p[u]
        q[idx]=a*q[l]+b*q[u]
        return max(abs(a)**2,abs(b)**2)
    if not t:
        if cut==1:x*=y
        if cut==2:y*=x
    a=mp.sqrt(x)*mp.expj(phi);b=mp.expj(psi);w=mp.sqrt(y)
    e[i]=r/(1-r)
    if not t:
        l=(i+(1 if h&1 else -1))%5;u=(j+(1 if h&2 else -1))%5
        line(i,l,(2*i-l)%5,1,a)
        line(j,u,(2*j-u)%5,1,b*w)
        den=1-s
    else:
        l=(i+(1 if h else -1))%5;u=(j+(-1 if h else 1))%5
        ic,jc={
            1:((1,a*b*w),(1,(1+a)*b*w)),
            2:((1,a*b),(w,(1+a*w)*b)),
            3:((w,b),(a*w,(1+a)*b)),
            4:((1,b*w),(1,(1+a)*b*w)),
            5:((w,b),(w,(1+a)*b))
        }[t]
        D1=line(i,l,u,*ic)
        D2=line(j,l,u,*jc)
        assert abs(D1-1)<100*mp.eps
        den=1-s+s*(1-r)*D2
    e[j]=(r*s if t else s)/den
    return p,q,e,1/((1-r)*den)

def data(z,c,raw,flags,tiny):
    v=[mp.mpf(t)if l>=4 or flags>>l&1 else mp.mpf(tiny)for l,t in enumerate(raw)]
    p,q,e,J=scalars(c,*v)
    m,n,k,i,j=map(int,c[:5])
    U=mp.fsum(e[a]*abs(q[a])**2 for a in (k,i,j))
    V=mp.fsum(e[a]*abs(p[a])**2 for a in (k,i,j))
    W=mp.fsum(e[a]*e[b]*abs(p[a]*q[b]-q[a]*p[b])**2 for a,b in combinations((k,i,j),2))
    z=mp.mpf(z)
    if z*U*V<=W:return None,mp.zero
    R=Ray(z,m,n,p,q,e)
    D=mp.fsum(e[a]**2*abs(p[a]*q[a])**2 for a in (k,i,j))
    return R,int(c[9])*J/(2*(1-z)*z*z*R.H**3*D)
def profiles(z,c,raw,tiny='1e-10',rule=True):
    active=int(c[10])
    rows=[]
    for f in range(16):
        if (f|active)!=15:continue
        R,g=data(z,c,raw,f,tiny)
        if R is None:continue
        weight=float((-1)**f.bit_count()*g)
        rec=dict(flags=f,delta=float(R.delta),
                 direct=weight*direct(R,96),coarse=weight*direct(R,48))
        if rule:
            rec['ray']=weight*spin5(R,R.quadrature())
        rows.append(rec)
    return rows
def select():
    # Adjacent double gluon, separated double gluon, adjacent qqbar, reflected qg.
    return [next(c for c in charts() if tuple(c[:9])==key) for key in [
        (0,4,1,2,3,1,0,0,0),(0,4,2,1,3,0,1,0,2),
        (1,3,2,4,0,2,0,0,0),(0,1,2,4,3,4,1,0,0)]]
def run():
    out=[]
    raw=[.34,.46,.29,.37,1.42,2.18]
    with mp.workdps(175):
        for c in select():
            rows=profiles(.75,c,raw)
            rec=dict(chart=c.tolist(),rows=rows,**{k:sum(q[k]for q in rows)for k in ('ray','direct','coarse')})
            rec['max_scaled_difference']=max(abs(q['ray']-q['direct'])/(1+abs(q['direct']))for q in rows)
            print('K15',c[:9].tolist(),len(rows),rec['ray'],rec['direct'],rec['max_scaled_difference'],flush=True)
            assert rec['max_scaled_difference']<1e-7
            out.append(rec)
    save('hardcheck',dict(z=.75,tiny='1e-10',dps=175,coordinates=raw,profiles=out))
if __name__=='__main__':run()
