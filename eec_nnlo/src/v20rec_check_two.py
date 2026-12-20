"""Independent quadrature for the last four masks. Includes a raw angular test."""
from scipy.special import hyp2f1
from v20rec_two_kernel import two_raw,numeric
from v20rec_check import *
from v20rec_check_joint import table as joint
from v20rec_two import weight_moment
from flint import fmpq

def reference(h,n,H):
    # Numerical a,v integrals. No partial fractions or differential system.
    a,q=quad(n,2*h,h);q/=sum(q)
    v,p=quad(n,h,h);p/=sum(p)
    t=quad(n,2*h-1,2*h-3)[0]
    w=1-a[:,None]*(1-v[None,:])
    fact=2*(2*h-1)/(h-1)
    g=[1,fact*hyp2f1(1,1,h,v[None,:]/w),fact*hyp2f1(1,1,h,1-v[None,:]/w)]
    d=(p*v**0)[None,:]/(1-v[None,:]*(1-t[:,None]))
    @lru_cache(None)
    def inner(i,m,f,k,r):
        x=(q*a**i)@(g[f]*w**(-m))
        return d@(x*v**k*(1-v)**r)
    out=defaultdict(dict)
    for (j,A,B0,M,cy,cx,atom),cols in H.items():
        y=inner(*atom)
        for (i,c),coef in cols.items():
            key=(j,A,B0,M,cy,cx,1)
            out[i].setdefault((key,c),np.zeros((1,n)))[0]+=float(coef.real)*y
    return out

def compare_moments(h):
    from scipy.special import poch
    rows={}
    for n in [16,32,64,128]:
        errs=[]
        (b,c),wt=grid(quad(n,h-1,h),quad(n,h-.5,h-.5,True))
        wt*=b/beta(h,h)/beta(h-.5,h-.5)
        for a,v in [(.23,.37),(.55,.71),(.8,.04)]:
            l=1-a;r=1-v
            w=v+l*r
            U=v*b+l*r*(1-b)+2*np.sqrt(v*l*r*(1-b)*b)*c
            for opposite in [False,True]:
                X=w-U if opposite else U
                for j in range(-1,4):
                    for k in range(-1,4):
                        if min(j,k)>=0:continue
                        ref=0
                        for (m,p,q,s0,s1,J,f),coef in weight_moment(j,k,opposite):
                            z=v/w if f==1 else 1-v/w
                            K=2*(2*h-1)/(h-1)*hyp2f1(1,1,h,z) if f else 1
                            ref+=int(coef)*w**m*v**p*(l*r)**q*beta(h+s0,h+s1)/beta(h,h)/poch(h,J)*K
                        calc=np.sum(wt*b**j*X**k)
                        errs.append(abs(calc/ref-1))
        rows[n]=max(errs)
    return rows

def check(h):
    ctx.prec=272
    name='two'
    points=['0.1','0.5','0.9','C_parameter']
    T=load(name);b=C(str(h))-1
    H=numeric(T,b)
    values=two_raw(b,T,146,points)
    res={i:{}for i in groups[name]}
    for n in [16,32,64]:
        polys=reference(h,n,H)
        for i in res:
            errs={}
            for z in points:
                vv=outer(h,z,n,polys[i])
                errs[z]=max(abs(v/float(values[z][i,c].real.mid())-1)for c,v in vv.items())
            res[i][n]=errs
            print(i,n,errs,flush=True)
    angular=compare_moments(h)
    print('raw angular',angular)
    data=dict(h=h,method='a,v,t,y,z direct after angular reduction, plus separate spherical two-denominator check',
              max_relative=res,angular=angular)
    (results/'v20rec_check_two.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':check(4.37)
