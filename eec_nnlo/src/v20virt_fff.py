"""Independent all-angle Fff check using only its four-quark tree.
No second five-parton subtraction and no interpolated values enter this quadrature.
"""
import sys, csv, json, ctypes, subprocess
from v20virt_grid import root, work, quadrature, angular_data, idx, ct, np

def build():
    from v9cone_b import code
    work.mkdir(parents=True,exist_ok=True)
    fn=work/'fff.cpp'
    src="""#include <cmath>
using T=long double;
T sq(T a){return a*a;}
""" +code(3)+"""
constexpr int pairs[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
constexpr int idx[4][4]={{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
#ifdef _WIN32
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
extern "C" EXP void batch(int n,const double *s,double *x){
 for(int t=0;t<n;t++,s+=6) {
    T val=0;
    for(auto &o:pairs){
        int i=o[0],j=o[1],k=o[2],m=o[3];
        T a=s[idx[i][j]],b=s[idx[i][k]],c=s[idx[i][m]],d=s[idx[j][k]],e=s[idx[j][m]],f=s[idx[k][m]];
        T D[4]{};
        tree3(a,b,c,d,e,f,b*e-c*d,D);
        val+=D[0]*(4*logl(f)/3-T(20)/9);
    }
    x[t]=val;
 }
}
"""
    if not (work/'fff.dll').is_file() or not fn.is_file() or fn.read_text(encoding='utf-8')!=src:
        fn.write_text(src,encoding='utf-8')
        subprocess.run(['g++','-march=x86-64','-O3','-fno-math-errno','-shared','fff.cpp','-o','fff.dll'],cwd=work,check=True)
    f=ctypes.CDLL(str(work/'fff.dll')).batch
    f.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];f.restype=None
    def fn(s):
        s=np.ascontiguousarray(s,dtype='d')
        out=np.empty(s.shape[:-1])
        f(out.size,s.ctypes.data,out.ctypes.data)
        return out
    return fn
def eval_f(z,n,m,kernel,exp=(2,1.35,3)):
    g,w=quadrature(n)
    (gx,wx),(gy,wy),(gr,wr)=[(g**p,w*p*g**(p-1)) for p in exp]
    phi=np.pi*(np.arange(2*m)+.5)/(2*m)
    ans=[]
    for part in range(6):
        if part in (2,3):
            # Split at the change between the straight and circular boundary.
            xi=.5*(1+(1+np.sqrt(1-z))/np.sqrt(z))
            bend=np.arccos(-1/np.sqrt(1+xi*xi))/np.pi
            t,q=quadrature(m)
            az=np.pi*np.r_[t*bend,bend+(1-bend)*t]
            wa=np.r_[q*bend,q*(1-bend)]
        else:
            az=phi;wa=1/(2*m)
        val=0.
        for j in range(0,n,max(1,120000//(2*m*n*n))):
            sl=slice(j,j+max(1,120000//(2*m*n*n)))
            X,Y,R,A=np.meshgrid(gx[sl],gy,gr,az,indexing='ij')
            W=wx[sl,None,None,None]*wy[None,:,None,None]*wr[None,None,:,None]*wa/(X*Y)
            s,U=angular_data(z,part,X,Y,R,A,'hard')
            H=kernel(s)*U
            if part in (0,1,4,5):
                sc,V=angular_data(z,part,X,Y,R,A,'colraw')
                # Compute the collinear residue directly from the limiting kinematics.
                i,j=((part,2) if part<2 else (2,3))
                k,l=[a for a in range(4) if a not in (i,j)]
                P=sc[...,idx(i,k)];Q=sc[...,idx(j,k)]
                a=P+Q
                b=sc[...,idx(i,l)]+sc[...,idx(j,l)]
                h=sc[...,idx(k,l)]
                T=a/b+b/a+2*h/(a*b)
                xy=P*Q/a**2
                den=sc[...,idx(i,j)]
                lt=np.log(den)
                pref=V/den*T*(1-2*xy)
                q0=np.log(den*xy)/2
                H+=pref*(q0*((4*lt/3-20/9)-4*q0/3)*Y-(4*lt/3-20/9+8*np.log(Y)/3))
            val+=float(np.sum(H*W))
        ans.append(val)
    return np.array(ans)
def main():
    kernel=build()
    refs={r['z']:float(r['Cff'])for r in csv.DictReader((root/'results/nf2.csv').open(encoding='utf-8'))}
    hard=json.loads((root/'results/v20hard.json').read_text(encoding='utf-8'))['points']
    checks=[]
    for q in (sys.argv[1:] or ['0.5']):
        z=float(q);c=ct(z,100,64)[1,5]
        for n,m in ((10,8),(16,12),(24,16)):
            arr=eval_f(z,n,m,kernel)
            val=float(np.sum(arr)-c)
            target=refs[str(z)]-float(hard[str(z)]['total'][5])
            checks.append(dict(z=z,n=n,m=m,cells=arr.tolist(),ct=c,four=val,target=target,delta=val-target))
            print(q,n,m,val,target,val-target,flush=True)
    (root/'results/v20virt_fff.json').write_text(json.dumps(checks,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':main()
