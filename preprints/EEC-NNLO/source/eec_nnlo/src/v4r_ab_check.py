"""Separate 1/(uv) into single-axis quadratures and use the original CDR traces."""
from v4r_check import direct,np,jac,beta,gamma
from v4r_ab_eval import ROOT,loadrows,acb,json,ctx,exact_ab
from scipy.special import hyp2f1
def reduced(rows,x,y,z,h):
    out=0
    for (l,j,i,b,d,n,v,both),num,den in rows:
        def evaluate(x,y):
            w=(1-y)/(1-z*y)
            alpha=x/w
            e=1-h
            r=np.polyval(num[::-1],e)/np.polyval(den[::-1],e)
            val=r*z**l*(1-z)**j*alpha**(i-1)*(1-alpha)**b*(1-w)**(d-1)*w**(i+b-n-1)*(1-z*w)**(1-i-b+n)/(1-x)**v
            if both:val*=hyp2f1(1,1,h,(1-z*w)/(1-z*x))*(1-z*w)/(1-z*x)
            return val
        out+=(evaluate(x,y)+evaluate(y,x))/2
    return out
def energy(rows,grid,h,N=100):
    e=1-h
    norm=(np.exp(np.euler_gamma*e)*gamma(h)/gamma(2*h))**3*beta(2*h,h)/(2*h*beta(h,h))
    ans=[]
    a,wa=jac(N,2*h,2*h-3)
    y,wy=jac(N,2*h,4*h-3)
    a=a[:,None]
    for z in grid:
        x=(1-y)*a/(1-z*y)
        m=(1-y)*(1-a)
        wt=(x*y)**(2*h)*m**(2*h-1)*(1-y)/(1-z*y)*norm*(z*(1-z))**(h-1)
        wt*=wa[:,None]*wy/(a**(2*h-1)*(1-a)**(2*h-4)*y**(2*h-1)*(1-y)**(4*h-4))
        ans.append(np.sum(wt*reduced(rows,x,y,z,h)))
    return ans
def run():
    rows=loadrows()
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    tst=energy(rows,list(map(float,grid)),3.75)
    ctx.dps=55
    ref=exact_ab(acb('-2.75'),grid,16000,220)
    errs=[abs(v/float(g.real)-1) for v,g in zip(tst,ref)]
    print('energy',errs,flush=True)
    ang=[]
    for x,y,z in [(.16,.21,.93),(.31,.28,.96)]:
        val=direct(x,y,z,10,both=True,order=12)['0_5']+direct(y,x,z,10,both=True,order=12)['0_5']
        ref=reduced(rows,x,y,z,4)
        print(x,val,ref,abs(val/ref-1),flush=True)
        ang.append(dict(x=x,y=y,z=z,D=10,direct=val,ref=ref,relative=abs(val/ref-1)))
    obj=dict(energy_D=9.5,grid=grid,energy_relative=errs,angular=ang)
    (ROOT/'results/v4r_ab_check.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':run()
