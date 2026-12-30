"""Two disjoint collinear pairs in the lifted subtraction. Spin-averaged diagnostics."""
from v13local import *
from v13spin import spin
from functools import lru_cache
from v13cs import parts,projection,mp,series
def hard():
    a=np.array([[2,1,2],[1,-2,2],[-3,1,-4]],R)
    p=np.column_stack([np.sqrt((a*a).sum(1)),a])
    return p/p[:,0].sum()
# Project a homogeneous cubic in (F,N,f) after stripping one F.
def basis(F,N,f):return [F*F,F*N,N*N,F*f,N*f]
samples=[(1,2,1),(1,3,1),(1,4,1),(1,2,3),(1,4,3)]
iv=np.linalg.inv([basis(*w) for w in samples]).astype(R)
def testrow(M,x,z,t,u,F,N,f):
    def c(i,j):return N if g in (i,j) else 2*F-N
    def make(i,h):
        q,v,w=kernel(h,0)
        return N*v+f*w if g==i else F*q
    def wt(i,h):
        if g==i:return .5
        a=2/(1-h)-1-h
        d=2/h-2+h
        return ((F-N/2)*a+N*d/2)/(F*(a+d))
    rr=0;sub=0
    for g in range(3):
        a,b=[i for i in range(3) if i!=g]
        T=(2*M[a,b]+M[a,g]**2+M[b,g]**2)/(M[a,g]*M[b,g])
        base=T*R(2)/3
        rr+=base*make(0,x)*make(1,z)
        for i,j,h,l,r,s in [(0,1,x,z,t,u),(1,0,z,x,u,t)]:
            if r>=s:continue
            for H,w in [(M[i,2],c(i,2)),(l*M[i,j],c(i,j)*wt(j,l)),((1-l)*M[i,j],c(i,j)*wt(j,1-l))]:
                d=r/(H*s)
                if d>=1:continue
                q,v,p=bump(s,H)
                B=N*v+f*p if i==g else F*q
                a=make(i,h)+2*d*(1-d)*B
                sub+=base*w/(2*(N if i==g else F))*make(j,l)*a
    return rr,sub
def compare(u,ratio):
    p=hard();M=inv(p);t=u*ratio
    x=R('.36');z=R('.61')
    expect=iv@np.array([testrow(M,x,z,t,u,*v) for v in samples])
    v=R(0);w=R(0)
    for ph in range(4):
        A=split(p[[0,2,1]],x,t/M[0,2],R('.32')+ph*np.arccos(R(-1))/2)
        for psi in range(4):
            B=split(A[[3,2,0,1]],z,u/inv(A)[3,2],R('.61')+psi*np.arccos(R(-1))/2)
            s=inv(B)
            assert abs(s[0,1]/u-1)+abs(s[3,4]/t-1)<1e-10
            w+=spin(s)[:,0]*t*u/16
            v+=np.stack((five()(s).sum(1),ct(s)[0][:,0]),axis=1)*t*u/16
    angular=np.max(abs(w)/(1+abs(expect[:,0])))
    err=np.max(abs(v-expect)/(1+abs(expect)),axis=0)
    print('ratio',ratio,'u',u,'error',err,'angular',angular,flush=True)
    if u==R('1.e-5'):print(v,expect,flush=True)
    return dict(u=float(u),ratio=float(ratio),projected=expect.astype(float).tolist(),direct=v.astype(float).tolist(),scaled=err.astype(float).tolist(),spin_mean=w.astype(float).tolist(),angular=float(angular))
def run():
    res=[]
    for ratio in ('.04','.17','.8','12'):
        for u in ('1.e-5','1.e-7','1.e-9'):
            res.append(compare(R(u),R(ratio)))
    return dict(scope='Fixed fractions. Columns are spin-averaged t*u times RR, lifted CT. Sixteen azimuth choices. No z measurement.',colors=cols,rows=res)
if __name__=='__main__':
    (root/'results/v13double.json').write_text(json.dumps(run(),indent=1)+'\n')
