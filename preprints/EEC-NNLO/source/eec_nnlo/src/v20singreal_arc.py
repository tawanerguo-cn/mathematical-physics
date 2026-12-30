"""Local angular jets in the K azimuth. Independent of compiled projector."""
from v20singreal_exact import *
import time
def setup(t):
    v=(1-2*t+2*t*t)
    x=(1-2*t)/v;s=2*t*(1-t)/v
    data=kinematics(Q(1,2),Q(3,4),0,0,Q(3,5),Q(1,3),axis=(x*Q(3,5),s,x*Q(4,5)))
    return data,2/v
def reduce(p,ch):
    f=Full(p,ch)
    for i,j in combinations(range(f.m),2):f.couple(i,j)
    for i in range(f.m):f.residue(i)
    W=(Q(3),Q(1),Q(5))
    dirs=[sub(p,scale(W,2*dot(W,p)/norm(W)))for p in E]
    f.constant=sum(f.remainder(scale(p,j))for p in dirs for j in [-1,1])/6
    return f
def asjet(a):return a if isinstance(a,arb_series)else arb_series([a])
def exact_response(f):
    """Check the differential identities before logarithms are combined."""
    u=asjet(f.constant);count=0
    def master(D,d,e,left,right):
        nonlocal count
        D,d,e=map(asjet,(D,d,e));s=asjet(1)
        h=(s if left else d)*(s if right else e)
        if left or right:
            delta=D*D
            q=(D/(2 if left and right else h.sqrt())).log()/D
        else:
            delta=D*D-d*e
            a=delta.sqrt()
            q=((D+a)/h.sqrt()).log()/a
        ode=2*delta*q.derivative()+delta.derivative()*q-2*D.derivative()+D*h.derivative()/h
        assert all(ode[k].contains(0)and ode[k].is_finite()for k in range(ctx.cap-1))
        count+=1
        return q
    for (i,j),(a,b)in f.pairs.items():
        u+=master(1-dot(f.n[i],f.n[j]),f.d[i],f.d[j],f.g['null'][i],f.g['null'][j])*a
    for i in range(f.m):
        a=f.single[i][0]
        if f.g['null'][i]:
            for (j,k),(v,b)in f.pairs.items():
                if i in (j,k):a+=v/(1-dot(f.n[j],f.n[k]))
            assert all(a[k].contains(0)and a[k].is_finite()for k in range(ctx.cap))
        else:u+=master(1,f.d[i],1,False,False)*a
    return u,count
def run():
    ctx.dps=82;ctx.cap=10
    mid=Q(3,10);rad=Q(1,40)
    t=arb_series([mid,rad]);data,d=setup(t)
    D=(arb(25)/32).sqrt();w=D/(3+D);jac=1/(D*(1-w)**2)
    wt=(1-Q(4,5)*(1-2*t)/(1-2*t+2*t*t))*d*jac/arb.pi()
    record=dict(z=.5,P=9/16,L=.6,w=str(w),y=0,center=str(mid),radius=str(rad),terms=[])
    for j in range(3):
        f=reduce(data,j);ans,n=exact_response(f)
        rel=ans*wt
        row=dict(channel=j,masters=n,coefficients=[str(rel[k]) for k in range(ctx.cap)])
        record['terms'].append(row)
        print(j,n,rel[0],flush=True)
    (ROOT/'results/v20singreal_arc.json').write_text(json.dumps(record,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    from v20singreal import guard
    guard()
    run()
