"""High-precision reproduction of unusually large five-body weights.
External mpmath calculation from the raw Wick contractions, no clipping."""
from v20sing import *
from v20sing_radial import RAW
from mpmath import mp
from singlet_born import Gs
from itertools import combinations
def replay(v,z):
    a,w,r,b,L,c,h=map(mp.mpf,map(float,v))
    z=mp.mpf(z)
    P=a*a;H=1-P;D=mp.sqrt(1-z*H);t=D*(1-w)+w;q=D*w+(1-w)
    u=H*w/t;y=H*(1-w)/q;S=z*u*y;U=u-S;W=y-S;Z=z*P/(D*D)
    A=mp.matrix([0,0,1]);B=mp.matrix([2*mp.sqrt(Z*(1-Z)),0,1-2*Z])
    def cr(x,y):return mp.matrix([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]])
    def dist(x,y):return mp.fdot(x-y,x-y)/4
    def draw(l,d,f):
        j=int(4*d);D=(4*d-j)**2;ax=l[j]
        n=cr(ax,A if abs(ax[2])<mp.mpf('.9') else mp.matrix([1,0,0]))
        n=n/mp.norm(n)
        N=ax*(1-2*D)+2*mp.sqrt(D*(1-D))*(n*mp.cospi(2*f)+cr(ax,n)*mp.sinpi(2*f))
        return N,8/sum(1/mp.sqrt(dist(N,b)) for b in l)
    C,ja=draw([A,-A,B,-B],r,b)
    K,jb=draw([A,B,C,-C],c,h)
    e=1-L*L
    def shift(l):
        f=(1-L)**2*mp.fdot(l,K)/2-e/2
        u=dist(l,K)+L*L*(1-dist(l,K))
        return (l*L+K*f)/u,u
    Cp,E=shift(C);Dp,F=shift(-C)
    ac,ad,bc,bd=U*E*dist(A,Cp),U*F*dist(A,Dp),W*E*dist(B,Cp),W*F*dist(B,Dp)
    h,i,k,m=U*e*dist(A,K),W*e*dist(B,K),P*e*dist(C,K),P*e*dist(-C,K)
    Ac,Ad,Bc,Bd=U*dist(A,C),U*dist(A,-C),W*dist(B,C),W*dist(B,-C)
    cd=P*L*L
    def real(s):
        @lru_cache(None)
        def ip(x,y):
            return sum(p*(int(bool(x&1<<a) and bool(y&1<<b))+int(bool(y&1<<a) and bool(x&1<<b)))
                    for p,(a,b) in zip(s,combinations(range(5),2)))
        acc=mp.zero
        for sign,mom,sig,den in RAW['diagrams']:
            num=sum(c*mp.fprod(ip(mom[a],mom[b]) for a,b in term)
                    for c,term in RAW['kernels'][','.join(map(str,sig))])
            acc+=sign*num/(8*mp.fprod(ip(a,a)/2 for a in den))
        return acc
    s1=-4*(Ac/(h*k)-Ad/(h*m)-Bc/(i*k)+Bd/(i*m))
    s2=-4*(S/(h*i)-Ad/(h*m)-Bc/(k*i)+P/(k*m))
    z1=real([S,ac,ad,h,bc,bd,i,cd,k,m])-s1*Gs(S,Ac,Ad,Bc,Bd,P)
    z2=real([ac,S,ad,h,bc,cd,k,bd,i,m])-s2*Gs(Ac,S,Ad,Bc,P,Bd)
    z3=real([h,ac,ad,S,k,m,i,cd,bc,bd])
    J=a*H/(t*q)*(u*y)**2*2*L*P*e/64*ja*jb
    return [2*z1*J,4*z2*J,4*z3*J,J]
def run():
    out=[]
    for z in (.37,.5):
        gen=qmc.Sobol(7,scramble=True,bits=52,seed=4782067)
        peak=0.
        for s in range(64):
            v=gen.random(65536);y=weights5(v,z)
            i=int(np.argmax(abs(y)))//4
            p=max(abs(y[i]))
            if p>peak:peak=p;row=v[i].copy();low=y[i].copy();idx=s*65536+i
        with mp.workdps(65):h=replay(row,z)
        fast=weights5(row[None],z,audit=False)[0]
        diff=float(max(abs(low-np.array(h,float))))
        print(z,idx,row,fast,low,diff,flush=True)
        out.append(dict(z=z,index=idx,x=row.tolist(),double=fast.tolist(),replayed=low.tolist(),
                   mp65=[mp.nstr(x,45) for x in h],max_weight_change=diff))
    (R/'v20sing_peaks.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
