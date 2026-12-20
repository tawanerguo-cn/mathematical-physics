"""Evaluate the physical six-color W through the finite NNLO-RR term
by logarithmic power series on the two exact connections."""
from v20fourw_transport import Engine,as_poly,C,ctx,R,Jet,read,root,Q,poly,parse,specialize,json,gzip,time
from v20fourw_end import channels,hermite,basis
from v20fourw_period import periods
from collections import defaultdict,Counter
import sys

def lift(d,h):
    count=Counter()
    for row in h['rows']:
        for i,j,p,q in row:count[i]=max(count[i],5-j)
    for m in range(5,1,-1):
        for i in [k for k,v in count.items()if v==m]:
            for v,s,c in d['matrix'][i]:count[v]=max(count[v],m-1)
    ids=[(i,j)for i in count for j in range(count[i])]
    index={key:i for i,key in enumerate(ids)}
    M=[]
    for i,j in ids:
        M.append([(index[v,j-1],s,int(c)if c.q==1 else R(c))
                  for v,s,c in d['matrix'][i]]if j else [])
    return ids,index,M

class Final(Engine):
    def __init__(self,d,h,order=4):
        self.ids,idx,self.mat=lift(d,h)
        self.N=len(self.mat)
        self.nout=6*(order+1)
        self.order=sorted(range(self.N),key=lambda i:self.ids[i][1])
        self.denom={s:as_poly(poly(parse(s).num,Q(h['z'])).coeffs())for s in h['powers']}
        self.structure=h['powers']
        self.poles=[complex(v)for f in self.denom.values()for v in f.complex_roots()]
        self.edge=[];group=defaultdict(list)
        for c,row in enumerate(h['rows']):
            for i,j,p,r in row:
                for u in range(order+1-j):
                    n=self.N+(order+1)*c+j+u
                    f=idx[i,u]
                    if p:self.edge.append((f,n,as_poly(p)))
                    if r:group[n,tuple(r)].append(f)
        self.groups=[(n,as_poly(r),a)for (n,r),a in group.items()]
        print('lift',self.N,sum(map(len,self.mat)),len(self.groups),len(self.edge),flush=True)
    def init(self,z,k,n,order=4):
        p=[]
        for j in (0,1,5):
            p+=periods(j,z,k,order,n)
        return [C(p[i][q])for i,q in self.ids]+[C(0)]*self.nout

def test(n=48,dps=60,sign=1,num=1,den=2):
    if not 0<num<den or sign not in(-1,1):raise ValueError('open angle and path sign')
    st=time.monotonic()
    ctx.dps=dps
    a=Q(num,den);z=R(a)
    f=root/f'results/v20fourw_h5_{num}_{den}.json.gz'
    if f.exists():
        d=specialize(channels(),a)
        h=json.loads(gzip.decompress(f.read_bytes()))
    else:d,h=hermite(channels(),a)
    engine=Final(d,h)
    point=.5
    if float(z)>.60:point=1.12/(1+float((1-z).sqrt()))-.12
    if min(abs(point-t)for t in engine.poles)<1.e-4:point+=.001*(1-point)
    val=engine.init(z,R(point),3*n)
    print('anchor',time.monotonic()-st,flush=True)
    ctx.cap=n
    L=engine.go(val,n,0,sign,point)
    print('left',time.monotonic()-st,flush=True)
    U=engine.go(val,n,1,sign,point)
    ctx.cap=5;b=Jet([0,1])
    pref=(-2*R.const_euler()*b).exp()/(1+b)/(2+2*b).gamma()
    V=[x-y for x,y in zip(U,L)]
    assert all(u.is_finite()for u in V)
    raw=[Jet([q.real for q in V[i:i+5]])*pref for i in range(0,len(V),5)]
    result=dict(z=str(a),point=point,n=n,dps=dps,sign=sign,colors=basis,powers=[-2,-1,0,1,2],
        dimension=h['dimension'],max_imag=max(float(abs(u.imag).upper())for u in V),
        raw=[[v[j].str(32)for j in range(5)]for v in raw])
    print('done',time.monotonic()-st,result,flush=True)
    return result
def run(n=48,dps=60,sign=1,num=1,den=2):
    result=test(n,dps,sign,num,den)
    (root/f'results/v20fourw_finite_{num}_{den}_{n}.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
