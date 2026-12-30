"""Single-pair angular strata, with one hard ordered four-parton integral."""
from v20np5fa_kernels import load,save,root,work
from v20np5fa_four import code as fourcode
from functools import lru_cache
from mpmath import mp
from v20pure import cauchy,mul
from v20np5fa_counter import tree
import subprocess,time,numpy as np,sys
def correction_rows(fl):
    # Q and J moments of (1-2u*x*(1-x))^-1, divided by the original
    # moment. Only orders 1 and 2 enter after the factor 1-B^nu and the
    # extra non-pole angular measure. Coefficients of u^n are geometric.
    from math import comb
    def B(i,j):return 1/(i*comb(i+j-1,i))
    def H(i):return sum(1/j for j in range(1,i+1))
    rows=[(0.,0.)]
    for n in range(1,88):
        if fl==0:
            a=B(n+1,n)+B(n+3,n)
            b=2*sum(B(n+k,n)*(H(n-1)-H(2*n+k-1))for k in (1,3))
            w=(a,b+1.5*a)
        else:
            a=sum(c*B(n+i,n+i)for i,c in enumerate((1,-2,1)))
            b=4*sum(c*B(n+i,n+i)*(H(n+i-1)-H(2*n+2*i-1))for i,c in enumerate((1,-2,1)))
            w=(a,b+11/6*a)
        rows.append([v*2.**n for v in w])
    return np.array(rows).T
def approx(row):
    from numpy.polynomial import Chebyshev as Ch,Polynomial as P
    p=Ch.interpolate(lambda u:P(row)((1+u)/2),19).convert(kind=P)
    t=np.linspace(-1,1,1001)
    assert np.max(abs(p(t)-P(row)((1+t)/2)))<3e-12
    return p.coef
def helper():
    v=[]
    for fl in (0,1):
        for row in correction_rows(fl):
            p=approx(row)
            w='0.'
            for c in p[::-1]:w='('+w+'*t+('+repr(float(c))+'))'
            v.append(w)
    return '''inline void adjust(T r,T* q,T* g){
    T t=1-2*r;
    q[0]=r*%s;
    q[1]=r*%s;
    g[0]=r*%s;
    g[1]=r*%s;
}
'''%tuple(v)
def code():
    body=fourcode().replace('constexpr int mxrate=12;','constexpr int mxrate=20;')
    body=body.replace('std::array<std::array<Vec,3>,4>','std::array<std::array<Vec,3>,8>')
    i=body.index('        if(k>0)sigma');j=body.index('        int c=sigma',i)
    body=body[:i]+r'''
        const int c0=o[2-inv],d0=o[3+inv],leg=k%4;
        // Local angular radius s_PL s_PR / s_LR, P=a,i,j,b respectively.
        if(leg==0){sigma[qa]++;sigma[b0]++;sigma[d0]--;}
        if(leg==1){sigma[b0]++;sigma[gg]++;sigma[c0]--;}
        if(leg==2){sigma[gg]++;sigma[e0]++;sigma[d0]--;}
        if(leg==3){sigma[e0]++;sigma[qa]++;sigma[c0]--;}
        const int coll=sector>=4?5:(rev?3:1);
        int a=ext?0:2*(sigma[1]+sigma[3]+sigma[5]);
        int b=2*(sigma[coll]+int(k>=4&&(coll==c0||coll==d0)));
    '''+body[j:]
    body=body.replace('py=dy&&b>0;','py=dy&&(coll==b0||coll==e0||coll==gg);')
    body=body.replace('T sub[4]; S W[4],U[4];','T sub[8]; S W[8],U[8];')
    i=body.index('            Shift h[');j=body.index('            if((xi',i)
    body=body[:i]+'            Shift h[8]={'+','.join('Shift(sector,chart,rev,pos,%d,inv)'%k for k in range(8))+'};\n'+body[j:]
    body=body.replace('k<4;k++','k<8;k++')
    # Restore the Legendre routines, where k also indexes polynomial degree.
    body=body.replace('if(j<8)v','if(j<4)v')
    i=body.index('                const T add[]');j=body.index('            }\n        }\n        for(int l=0;l<count;',i)
    body=body[:i]+r'''
                const auto y=LOG[a.rev];
                T qa=y[o[0]],b=y[o[1+g]],c=y[o[2-g]],d=y[o[3+g]],ep=y[o[4-g]],f=y[o[5]];
                T h=b+ep+f-qa;
                T omega[]={h+qa+b-d,h+b+f-c,h+f+ep-d,h+qa+ep-c};
                T B=c+d-(sumcap?std::log(e[o[0]]*e[o[5]]+e[o[1+g]]*e[o[4-g]]):std::max(qa+f,b+ep));
                if(neutral){
                    T u=e[o[0]]*e[o[5]],v=e[o[1+g]]*e[o[4-g]];
                    B+=T(1.64493406684822643647L)*u*v/sq(u+v);
                }
                // c,d correspond to opposite pairs {a,j},{i,b}.
                int c0=o[2-g];
                T chi=c0==5?1:c0==0?0:c0==1||c0==3?CV:CU;
                T F[]={chi,1-chi};
                constexpr int mask[]={3,5,9,6,10,12};
                int H[]={mask[o[0]],mask[o[1+g]],mask[o[5]],mask[o[4-g]]};
                for(int k=0;k<8;k++){
                    const S M=exp4(omega[k%4]+(k>=4?B:0)-a.sub[k]);
                    T val=amp*F[(k%2)^(k/4)];
                    for(int j=0;j<5;j++)a.U[k][j]+=val*M[j];
                    if(quad&&c0!=0&&c0!=5&&(H[k%4]&H[(k+1)%4]&12)){
                        const T* corr=adj[int(c0==1||c0==3)^(k%2)][int(k%4==1||k%4==2)];
                        T r=amp*(k<4?1:-1);
                        for(int j=1;j<5;j++)a.U[k][j]+=r*(corr[0]*M[j-1]+(j>1?corr[1]*M[j-2]:0));
                    }
                }
    '''+body[j:]
    body=body.replace('const T fac=I.w*',r'''
            T cu=quad?I.u*I.v:std::sqrt(I.u*I.v),cv=quad?I.h*I.k:std::sqrt(I.h*I.k);
            T CU=cu/(cu+cv),CV=cv/(cu+cv);
            T adj[2][2][2];
            if(quad){adjust(CU,adj[0][0],adj[0][1]);adjust(CV,adj[1][0],adj[1][1]);}
            const T fac=I.w*''')
    body=body.replace('bool legacy_ratio=false;','bool legacy_ratio=false;\nbool split_az=false,sumcap=false,neutral=false;')
    i=body.index('        for(int bi=0;bi<n;bi++){');j=body.index('            const T E[2][6]',i)
    body=body[:i]+r'''
        // Integrate each smooth azimuth interval individually.  At most two
        // roots, from s12 s34=s13 s24 and from s12 s34=s14 s23.
        T bd[4]={0,1}; int nbd=2;
        auto addroot=[&](T v){
            if(v>0&&v<1){bd[nbd]=v;nbd++;}
        };
        if(split_az){
            T q=t0*X;
            if(sector==4)q*=Y;
            if(sector==5)q=t0*Y;
            T slope=(sector&2)?eta-t0:-t0;
            if(sector==1||sector==3){
                T c=(1-Y*Y)/(1+Y*Y),D=c*(1+q*q),K=sq(1-q*q)+4*sq(q*c);
                T w=std::sqrt(D*D+3*K);
                for(T v:{q*(D+w)/K,3*q/(D+w)})if(v>0&&v<T(.5)){
                    T R=2*v/(1+std::sqrt(1-4*v*v));
                    addroot((R-q)/(X*Y*slope));
                }
            }else{
                T R=sector<4?q+X*Y*slope:sector==4?eta*X:eta+(1-eta)*X;
                T w=R/(1+R*R),a=sq((1-q*q)*w)-3*q*q;
                T c=std::abs(a)/(q*w*(1+q*q+std::sqrt(sq(1+q*q)-4*a)));
                if(c<1)addroot(std::sqrt((1-c)/(1+c))/(sector<4?Y:1));
            }
            for(int l=2;l<nbd;l++)for(int t=l;t>0&&bd[t]<bd[t-1];t--)std::swap(bd[t],bd[t-1]);
        }
        for(int seg=1;seg<nbd;seg++)for(int bi=0;bi<n;bi++){
            auto &B=az[bi];
            T scale=1+(ratio-1)*B.x;
            T len=bd[seg]-bd[seg-1];
            auto I=detector_image(sector,X,Y,bd[seg-1]+len*ratio*B.x/scale,r);
    '''+body[j:]
    body=body.replace('const T fac=I.w*','const T fac=len*I.w*')
    body=body.replace('rescale_az=az==-1;', 'split_az=argc>7&&std::atoi(argv[7])==1;\n    sumcap=argc>7&&std::atoi(argv[7])==2;\n    rescale_az=az==-1;')
    body=body.replace('bool legacy_ratio=false;',helper()+'bool legacy_ratio=false,quad=false;')
    return body.replace('sumcap=argc>7&&std::atoi(argv[7])==2;', 'sumcap=argc>7&&std::atoi(argv[7])>=2;neutral=argc>7&&std::atoi(argv[7])>=3;quad=argc>7&&std::atoi(argv[7])==4;')
@lru_cache(None)
def executable():
    src=work/'v20np5fa_pair.cpp';exe=src.with_suffix('.exe')
    work.mkdir(parents=True,exist_ok=True)
    text=code()
    if not src.exists()or text!=src.read_text(encoding='utf8')or not exe.exists()or src.stat().st_mtime>exe.stat().st_mtime:
        src.write_text(text,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-Isrc',str(src),'-o',str(exe)],cwd=root,check=True)
    return exe
def parts(z,n,m=3,az=1,tiny=1e-15,split=1):
    a=subprocess.check_output([str(executable()),*map(str,(z,n,m,az,tiny,0,split))],cwd=root)
    v=np.fromstring(a.decode(),sep=' ').reshape(8,3,5)
    assert np.isfinite(v).all()
    return v
@lru_cache(None)
def moments(z):
    def g(b):
        Q=b*(2*mp.beta(1,2*b)-2*mp.beta(1,1+2*b)+mp.beta(1,2+2*b))
        J=2*b*(mp.beta(2*b,2*b)-2*mp.beta(1+2*b,1+2*b)+mp.beta(2+2*b,2+2*b))
        y=mp.mpf(str(z))
        return [Q,J,2*tree(y,b,2,-2,2),tree(y,b,2,2,-2)]
    return cauchy(g)
def planes(z,v,shape=None):
    if shape is None:shape=np.array(load('shape_36_3_1e-16')['series'])
    P=moments(z)
    u=np.array(v).sum(1)
    pair=mul(P[0],u[[0,3,4,7]].sum(0))+mul(P[1],u[[1,2,5,6]].sum(0))
    tri=mul(P[2],shape[0])+mul(P[3],shape[1])
    xy=np.array(load('mobfaces_'+str(z))['total'])
    return dict(pair=pair,tri=tri,double=xy,sum=pair+tri-xy)
def run(z,n,m=3,az=1,split=1,counter_level=None):
    start=time.monotonic()
    v=parts(z,n,m,az,split=split)
    sh=np.array(load(('shapeneutral_'if split>=3 else 'shapesum_')+'32_2_1e-16')['series'])if split>=2 else None
    pr=planes(z,v,sh);a=pr['sum']
    if counter_level is not None:key='counter_%s_%d_%d_%d'%(z,counter_level,m,az)
    elif z in (.25,.5,.75):key='counter_%s_%d_3_1'%(z,32 if z==.5 else 26)
    else:key='counter_%s_%d_%d_%d'%(z,n,m,az)
    counter=np.array(load(key)['sum'])
    print('pair',z,n,m,az,split,round(time.monotonic()-start,2),'faces',a,'sum',a+counter,flush=True)
    save('pair_%s_%d_%d_%d_%d'%(z,n,m,az,split),dict(z=z,n=n,m=m,az=az,split=split,parts=v.tolist(),**{k:u.tolist()for k,u in pr.items()}))
    return a
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,*opts=arg.split(',')
        run(float(z),*map(int,opts))
