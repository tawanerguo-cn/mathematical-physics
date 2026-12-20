"""Independent 2D energy integral after angular IBP. No angular samples.
x=t(1-k)/(1-zk), y=tk. Project the m=0 face before expanding in b."""
from v20four_sphere import R,Jet,ctx,terms,col,endpoint,root
from math import ceil
import time,json,sys

def de(step,N):
    out=[]
    for j in range(-N,N+1):
        t=R(j)/step
        s=(R.pi()*t.sinh()).exp()
        out.append((1/(1+s),R.pi()*t.cosh()*s/(step*(1+s)**2)))
    return out

def integrate(z,n,N=None,split=True):
    st=time.monotonic()
    ctx.cap=4;z=R(z)
    N=N or int(2.95*n)
    p=de(n,N)
    H=1/(1+(1-z).sqrt())
    b=Jet([0,1])
    output=[Jet([0]) for _ in range(4)]
    for u,w in p:
        C,S=col(z,H*u)
        for j in range(4):output[j]+=2*H*w*(C[j]+S[j]/2)
    residue=output.copy()
    ctx.cap=3
    reg=[Jet([0]) for _ in range(4)]
    for i,(u,w) in enumerate(p):
        for v,q in p:
            cells=((H*u,u*v,1/v),(H*u*v,u,1)) if split else ((H*u,v,1/v),)
            for k,t,jac in cells:
                val=endpoint(z,k,t)
                for j in range(4):reg[j]+=2*H*w*q*jac*val[j]
        if i==0 or i==len(p)//2:print('row',i,len(p),round(time.monotonic()-st,2),flush=True)
    ctx.cap=4
    pref=((-2*R.const_euler()*b).exp()/(1+b)/(2+2*b).gamma())
    result=[pref*(output[i]+Jet([0]+[reg[i][k]for k in range(3)]))for i in range(4)]
    total=result+[result[0]+result[-1],result[1]-result[-1]/2]
    def write(x,m=4):
        return [[t[k].str(25) for k in range(m)]for t in x]
    return dict(z=z.str(25),n=n,N=N,split=split,dps=ctx.dps,basis=['G_F','G_A','D_q','E_0','FF','FA'],
                powers=[-2,-1,0,1],raw=write(total),residue=write(residue),regular=write(reg,3))

def run(n,N,dps,split,s='0.5'):
    ctx.dps=dps
    ctx.cap=4
    st=time.monotonic()
    data=integrate(s,n,N,split)
    name=f'v20four_uv_{n}_{N}_{dps}_{int(split)}.json'
    print('time',time.monotonic()-st,data['raw'],flush=True)
    (root/'results'/name).write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
    return data
if __name__=='__main__':
    a=list(map(int,sys.argv[1:])) or [7,20,130,1]
    run(*a)
