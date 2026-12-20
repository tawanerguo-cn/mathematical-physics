"""Full disconnected cross-pair integral in the unpinched trace representation."""
from v18frobenius import *
from v18separate import angular as angular_basis
from v18weight import weighted
from multiprocessing import Pool
def asmp(z):
    return mp.mpc(mp.mpf(z.real.mid().str(54,radius=False)),mp.mpf(z.imag.mid().str(54,radius=False)))
def scalar(h,T,length=112):
    z=C(str(h.real),str(h.imag))
    I=integrals(z,{p for c,k,p in T},length)
    out=defaultdict(lambda:C(0))
    for (c,k,p),v in T.items():out[c]+=v*(1-z)**k*I[p]
    return {c:asmp(v)for c,v in out.items()}
def shape(h,x):
    return (x*(1-x))**(h-1)*mp.beta(2*h+2,4*h-2)*mp.hyp2f1(2*h+1,2*h+2,6*h,x)/(mp.beta(3*h,2*h)*mp.beta(h,h))
def trial(par):
    n,r,length,j=par
    mp.dps=48;ctx.prec=200
    b=mp.mpf(r)*mp.expjpi(mp.mpf(2*j)/n);h=1+b
    I=scalar(h,T,length)
    J=moments(h,table);v=W(h,1,4,0,-3)
    out=[]
    for s in angles:
        if s=='C_parameter':
            f,g,F=map(asmp,weighted(h,length+30))
            u,w=mass(h,0);r0,t=mass(h,1)
            a,beta=(t*f-w*g)/(u*t-r0*w),(u*g-r0*f)/(u*t-r0*w)
        else:
            x=mp.mpf(s)
            a,beta=basis(h,x)
            F=shape(h,x)
        assert abs(a*v[0]+beta*v[1]-F)<mp.mpf('1.e-27')*(1+abs(F))
        val={c:norm(h)*F*p for c,p in I.items()}
        for c,(u,w)in J.items():val[c]+=a*u+beta*w
        out.append(val)
    return b,out
def run():
    global T,table,angles
    mp.dps=48;T=assemble();table=json.load(open(root/'results/v18two.json'))
    angles=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99']
    angles.append('C_parameter')
    out=[]
    with Pool(4)as pool:
        for n,r,length in [(24,'.024',100),(32,'.016',142)]:
            res=pool.map(trial,[(n,r,length,j)for j in range(n//2+1)])
            data={x:{c:[mp.fsum((1 if j in (0,n//2)else 2)*(v[i][c]*b**k).real for j,(b,v)in enumerate(res))/n for k in range(6,-1,-1)] for c in res[0][1][0]} for i,x in enumerate(angles)}
            out.append(data)
            print(n,r,length,mp.nstr(data['0.5'],8),flush=True)
    err=max(abs(x-y)/(1+abs(y)) for a in angles for c in data[a]for x,y in zip(out[0][a][c],data[a][c]))
    print('error',mp.nstr(err,6),flush=True)
    (root/'results/v18answer.json').write_text(json.dumps(dict(scope='44 disconnected unpinched shapes, only pairs in different components. b=-epsilon, no other cuts',powers=list(range(-6,1)),values=data,scaled=err),default=str,indent=1)+'\n')
if __name__=='__main__':run()
