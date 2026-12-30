"""Independent checks of the s134 terms at nonresonant dimension."""
from v4r_check import direct,np,jac,beta,gamma
from v4r_all import ROOT,acb,json,ctx,loadrows,exact_more
from scipy.special import hyp2f1
def kernels(h,alpha):
    def L(s,A):return hyp2f1(1,h,2*h+s,1-A)
    # P follows from the primitive integral with its lower limit at zero.
    t,w=jac(50,2*h-1,1)
    return {'1':1,'P':(3*h-3)*np.sum(w*L(-1,np.asarray(alpha)[...,None]*t),axis=-1),
            **{f'L{s}':L(s,alpha) for s in range(-2,1)}}
def kernelval(rows,x,y,z,h,functions=None):
    # evaluate the angle average before multiplying the common energy measure
    w=(1-y)/(1-z*y)
    alpha=x/w
    if functions is None:functions=kernels(h,alpha)
    c=1-z
    e=1-h
    res=0
    for (l,j,i,b,d,W,v,key),num,den in rows:
        r=np.polyval(num[::-1],e)/np.polyval(den[::-1],e)
        res+=r*z**l*c**j*alpha**(i-1)*(1-alpha)**b*(1-w)**(d-1)*w**(W-1)*(1-z*w)**(1-W)/(1-x)**v*functions[key]
    return res
def energy(rows,grid,h,N=140):
    e=1-h
    norm=(np.exp(np.euler_gamma*e)*gamma(h)/gamma(2*h))**3*beta(2*h,h)/(2*h*beta(h,h))
    ans={k:[] for k in rows}
    a,wa=jac(N,2*h,2*h-3)
    y,wy=jac(N,2*h,4*h-3)
    a=a[:,None]
    kernels_a=kernels(h,a)
    for z in grid:
        x=(1-y)*a/(1-z*y)
        m=(1-y)*(1-a)
        wt=(x*y)**(2*h)*m**(2*h-1)*(1-y)/(1-z*y)*norm*(z*(1-z))**(h-1)
        wt*=wa[:,None]*wy/(a**(2*h-1)*(1-a)**(2*h-4)*y**(2*h-1)*(1-y)**(4*h-4))
        for k,r in rows.items():ans[k].append(np.sum(wt*kernelval(r,x,y,z,h,kernels_a)))
    return ans
def run():
    D=9.5
    h=(D-2)/2
    rows=loadrows()
    ang=[]
    for x,y,z in [(.62,.27,.38),(.32,.58,.81)]:
        vals=direct(x,y,z,10,mixed=True,order=16)
        errs={}
        for k,v in vals.items():
            r=kernelval(rows[k],x,y,z,4)
            errs[k]=abs(v-r)/(1+abs(r))
        print(x,max(errs.values()),flush=True)
        ang.append(dict(D=10,x=x,y=y,z=z,scaled_errors=errs))
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    tst=energy(rows,list(map(float,grid)),h)
    ctx.dps=58
    ref=exact_more(acb(1-h),grid,16000,260)
    data=[]
    for i,z in enumerate(grid):
        err={k:abs(tst[k][i]/float(ref[k][i].real)-1) for k in rows}
        data.append(dict(z=z,worst=max(err,key=err.get),max_relative=max(err.values())))
    print('energy',max(r['max_relative'] for r in data),flush=True)
    prev=json.loads((ROOT/'results/mi3_extra_check.json').read_text())[4]['ref']
    ctx.dps=105
    v=exact_more(acb('-2.000000000000000000001'),['.5'],terms=480,N=480)
    ratios={}
    for k,g in [('2_5','PPa_A3_B3'),('2_13','PPa_A3_T1'),('2_14','PPa_A3_T2'),('2_15','PPa_A3_T3')]:
        ratios[k]=float(abs(v[k][0]/acb(prev[g])-(-1 if k=='2_5' else 1)))
    print('mi3',max(ratios.values()))
    obj=dict(energy_D=D,angular=ang,energy=data,mi3_eps='-2.000000000000000000001',mi3_z='0.5',mi3_relative=ratios)
    (ROOT/'results/v4r_more_check.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':run()
