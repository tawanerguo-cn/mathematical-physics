"""Original traces versus exact two-axis Feynman angular tensors, at fixed energies."""
from v4r_check import direct,jac,np,ROOT,json
from scipy.special import hyp2f1
from functools import lru_cache
def reduced(rows,x,y,z,t,D,order=120):
    h=(D-2)/2
    R=z*x*y
    m=1-x-y+R
    A=x-R;B=y-R;U=1-y;V=1-x
    G=1-2*m*R/(A*B)
    ang,weight=jac(order,1,1)
    lam=np.sin(np.pi*ang/2)**2
    weight*=np.pi/2*np.sin(np.pi*ang)
    @lru_cache(None)
    def integral(e,f,k,j,l):
        a=lam*A*t/2
        b=(1-lam)*B*t/2
        H=a+b+(1-t)*((e<0)*lam*U+(f<0)*(1-lam)*V)
        arg=(a*a+b*b+2*e*f*a*b*G)/H**2
        return np.dot(weight,(e*a)**l*(f*b)**(j-l)/H**(2+j)*hyp2f1(1+j/2,1.5+j/2,h+.5+k+j,arg))
    vals={}
    for key,part in rows.items():
        n,v,d,r=part['parents']
        pref=1/(U**n*V**v*(U-m*t)**d*(V-m*t)**r)
        total=0
        for (a,b,c,i,s,g,k,j,l,o),num,den in part['rows']:
            coeff=np.polyval(num[::-1],1-h)/np.polyval(den[::-1],1-h)
            total+=coeff*A**a*B**b*R**c*m**i*t**s*(1-t)**g*G**o*sum(integral(e,f,k,j,l) for e,f in part['axes'])
        vals[key]=total*pref
    return vals
def run():
    tab=json.loads((ROOT/'results/v4r_sector.json').read_text())['pairs']
    data=[]
    for x,y,z,t,D in [(.38,.29,.935,.35,9.5),(.36,.28,.965,.54,10)]:
        l=direct(x,y,z,D,both=True,order=14,fixed_t=t)
        r=direct(y,x,z,D,both=True,order=14,fixed_t=t)
        ref=reduced(tab,x,y,z,t,D)
        err={k:abs(ref[k]-l[k]-r[k])/(1+abs(ref[k])) for k in tab}
        print(D,'worst',max(err.values()),max(err,key=err.get),flush=True)
        data.append(dict(x=x,y=y,z=z,t=t,D=D,ref=ref,quad={k:l[k]+r[k] for k in tab},error=err))
    (ROOT/'results/v4r_sector_check.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()
