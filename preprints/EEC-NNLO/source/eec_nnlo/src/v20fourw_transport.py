"""Specialize the final rational alphabet, Hermite reduce, then evaluate
the finite weight-four GPL. No sampling over any phase-space coordinates."""
from v20four_transport import Evolution,as_poly,psum,end_primitive,anchor,R,Jet,ctx,root,parse,poly,her,Q,C,S,P
from v20four_k import unpack,variable
from collections import Counter
import json,gzip,time,sys
from math import prod

def read(name='k'):
    return json.loads(gzip.decompress((root/f'results/v20fourw_{name}.json.gz').read_bytes()))
def specialize(data,z):
    # A coefficient can vanish at isolated rational z. In particular
    # 2*k^2*z^2-k^2*z-2*k*z+1=1-k at z=1/2.
    fs=data['connection_polys']
    D=prod(poly(parse(p).num,z)for p in fs)
    if D.gcd(D.derivative()).is_constant():return data
    from v20four_gpl import k,ring
    def describe(f):
        return variable(sum(t*k.num**j for j,t in enumerate(f.coeffs())if t))
    maps={s:[(describe(f),int(n))for f,n in poly(parse(s).num,z).factor()[1]]for s in fs}
    def convert(a):
        r=Counter()
        for j,s,v in a:
            for u,p in maps[s]:r[j,u]+=p*v
        return [[j,u,v]for (j,u),v in r.items()if v]
    d=dict(data)
    d['matrix']=[convert(a)for a in data['matrix']]
    d['connection_polys']=sorted({v for u in maps.values()for v,t in u})
    def spec(p):
        r=Counter()
        for (u,j,l,m),c in p:
            r[j,m]+=Q(c)*z**l
        return [[[0,j,0,m],str(c)]for (j,m),c in r.items()if c]
    d['weights']=[]
    for row in data['weights']:
        dst=[]
        for i,p,r in row:
            a=spec(p)
            if a:dst.append([i,a,spec(r)])
        d['weights'].append(dst)
    return d

class Engine(Evolution):
    def __init__(self,table,h):
        super().__init__(table,h)
        self.nout=4*len(h['rows'])
        grouping={}
        for c,color in enumerate(h['rows']):
            for i,j,p,r in color:
                if r:grouping.setdefault((4*c+j,tuple(r)),[]).append(i)
        self.groups=[(self.N+j,as_poly(r),idx)for (j,r),idx in grouping.items()]
    def segment(self,start,a,d,final=False):
        # Local GPL series in k=a+d x. At an endpoint take x -> 0,
        # allowing for specialization-dependent pole multiplicities.
        var=P([a,d]);X=S([0,1]);chains={}
        inv=S([1]);Ln=S([1]);shift=eshift=0
        for name,F in self.denom.items():
            f=F(var);r=f.coeffs();count=self.structure[name]
            if final and ((name=='k' and a==0)or (name=='k - 1' and a==1)):
                assert r[0].contains(0)
                shift+=1;eshift+=count-1;r=r[1:];chains[name]=S([1])
            else:
                chains[name]=S(f.derivative().coeffs())/S(r)
                if final:chains[name]*=X
            U=S(r).inv();inv*=U
            if final:Ln*=U**(count-1)
        if final:assert shift==1 and ctx.cap>eshift
        inv*=d
        phi={};expand={}
        for i in self.order:
            vals=[S([])]
            for r,label,c in self.mat[i]:
                key=r,label
                if key not in expand:expand[key]=[chains[label]*f for f in phi[r]]
                for j,f in enumerate(expand[key]):
                    if j==len(vals):vals.append(S([]))
                    if c==1:vals[j]+=f
                    elif c==-1:vals[j]-=f
                    else:vals[j]+=c*f
            if final and self.mat[i]:phi[i]=end_primitive(vals,start[i])
            elif final:phi[i]=[S([start[i]])]
            else:phi[i]=[vals[0].integral()+start[i]]
        expand.clear()
        agg={i:[S([])]for i in range(self.N,self.N+self.nout)}
        for n,F,idx in self.groups:
            coeff=S(F(var).coeffs())
            terms=list(phi[idx[0]])
            for i in idx[1:]:
                for j,v in enumerate(phi[i]):
                    if j==len(terms):terms.append(v)
                    else:terms[j]+=v
            for j,v in enumerate(terms):
                if j==len(agg[n]):agg[n].append(S([]))
                agg[n][j]+=coeff*v
        if not final:
            ans=[psum(phi[i][0])for i in range(self.N)]
            ans.extend(start[i]+psum((inv*v[0]).integral())for i,v in agg.items())
            return ans
        vals=[end_primitive([inv*y for y in V],start[i])[0][0]for i,V in agg.items()]
        for i,n,F in self.edge:
            f=F(var).coeffs()[:eshift+1];y=phi[i][0]
            vals[n-self.N]+=sum((u*y[j]*Ln[eshift-j-l]for l,u in enumerate(f)
                                for j in range(eshift-l+1)),C(0))
        return vals

def test(n=72,dps=68,sign=1,num=1,den=2,save=False):
    if not 0<num<den or sign not in(-1,1):raise ValueError('open angle and path sign')
    ctx.dps=dps;ctx.cap=n
    angle=Q(num,den)
    data=specialize(read(),angle)
    st=time.monotonic()
    f=root/'results/v20fourw_hermite.json.gz'
    if angle==Q(1,2)and f.exists():
        h=read('hermite')
    else:
        h=her(data,angle)
        if angle==Q(1,2)and save:
            with gzip.GzipFile(str(f),'wb',mtime=0)as fp:
                fp.write(json.dumps(h,separators=(',',':')).encode())
    engine=Engine(data,h)
    z=R(num)/den
    point=.5
    if float(z)>.60:point=1.12/(1+float((1-z).sqrt()))-.12
    if min(abs(point-t)for t in engine.poles)<1.e-4:point+=.001*(1-point)
    vals=[C(t)for t in anchor(data,R(point),z,4*n)]+[C(0)]*engine.nout
    print('anchor',time.monotonic()-st,flush=True)
    lo=engine.go(vals,n,0,sign,point)
    print('first',time.monotonic()-st,flush=True)
    hi=engine.go(vals,n,1,sign,point)
    ctx.cap=4;b=Jet([0,1])
    pref=(-2*R.const_euler()*b).exp()/(1+b)/(2+2*b).gamma()
    U=[v-w for v,w in zip(hi,lo)]
    assert all(u.is_finite()for u in U)
    jets=[Jet([q.real for q in U[i:i+4]])*pref for i in range(0,len(U),4)]
    d=dict(n=n,dps=dps,sign=sign,z=str(angle),point=point,colors=data['basis'],powers=[-2,-1,0,1],
        dimension=h['dimension'],max_imag=max(float(abs(u.imag).upper())for u in U),
        raw=[[j[k].str(32)for k in range(4)]for j in jets])
    print('done',time.monotonic()-st,d,flush=True)
    return d
def run(n=72,dps=68,sign=1,num=1,den=2):
    data=test(n,dps,sign,num,den,True)
    name=f'v20fourw_transport_{num}_{den}_{n}.json'
    (root/'results'/name).write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
