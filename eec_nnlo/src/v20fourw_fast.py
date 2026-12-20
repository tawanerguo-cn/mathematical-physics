"""Independent GMP local recurrence for the 780-period logarithmic
connection and its regularized Hermite antiderivative."""
from v20fourw_finite import *
from v20fourw_end import channels
from v20fourw_transport import specialize,poly,parse
from v20fourw_period import periods,start,endpoint_inverse,get,evalk
import subprocess,sys
from fractions import Fraction

exe=root/'build/v20fourw_fast.exe'
def compile_local():
    subprocess.run(['g++','-std=c++17','-O3','src/v20fourw_fast.cpp','-lgmp',
            '-o','build/v20fourw_fast.exe'],cwd=root,check=True)
def section(z):
    f=root/f'results/v20fourw_h5_{z.p}_{z.q}.json.gz'
    if f.exists():
        d=specialize(channels(),z)
        h=json.loads(gzip.decompress(f.read_bytes()))
    else:d,h=hermite(channels(),z)
    return d,h
def segment(poles,point,side,sign,speed=.48):
    center=complex(point)
    r=min(abs(side-u)for u in poles if abs(side-u)>1.e-17)
    if r<=0:raise ArithmeticError('coincident pole')
    dist=min(.13 if side==0 else .08,.32*r)
    target=side+(1-2*side)*dist+1j*min(.015,.2*dist)*sign
    ans=[]
    for goal in [center+.25j*sign,target]:
        while abs(center-goal)>1.e-14:
            radius=min(abs(center-q)for q in poles)
            delta=goal-center
            u=center+delta*min(1.,speed*radius/abs(delta))
            ans.append((center,u));center=u
    return ans+[(complex(side),center)]
def decimal(x):
    return x.mid().str(ctx.dps-4,radius=False).replace('e','@')
def local_t(j,z,k,n,dps,speed):
    # Q_a(t)=b int_t^1 chi/(s-a) ds. Propagate chi and Q as a single
    # triangular system. At the final endpoint recover P0 by adding
    # the missing M_0^{-1} chi_0 term. The scale cancels in this sum.
    ctx.cap=5
    data=get(j);L=data['letters'];m=len(data['names'])
    roots=[evalk(p,k,z)for p in L]
    rho=min(float(abs(1-a))for a in roots if not (a-1).is_zero())
    s=1-min(.24,rho*speed);u=s
    grid=[(1.,s)]
    while u>.36:
        radius=min(float(abs(u-a))for a in roots)
        target=max(.36,u-speed*radius)
        grid.append((u,target));u=target
    grid.append((0.,u))
    B=start(j,z,k,4)
    M1,_=endpoint_inverse(data,'1');M0,_=endpoint_inverse(data,'0')
    t0=L.index('0');t1=L.index('1')
    def apply(M,y):
        return [sum((R(M[i,l])*w for l,w in enumerate(y)if M[i,l]),Jet([]))for i in range(m)]
    ds=Jet([0,(1-R(s)).log()])
    v=B
    for i in range(1,5):
        w=[Jet([])for _ in B]
        for a,l,p,c in data['angular']:
            if p=='1':w[a]+=R(c)*v[l]
        v=[q*ds/i for q in w]
        B=[a+c for a,c in zip(B,v)]
    B1=apply(M1,B)
    size=m*(1+len(L));N=size*5
    links=[]
    for h in range(1,5):
        for i,l,s0,c in data['angular']:
            w=Q(c)*2;assert w.q==1
            links.append((h*size+i,(h-1)*size+l,L.index(s0),int(w)))
        for a in range(len(L)):
            for i in range(m):links.append((h*size+m+a*m+i,(h-1)*size+i,a,-2))
    a=[]
    def put(*u):a.append(' '.join(map(str,u))+'\n')
    put(max(256,4*dps),n,N,0,0,len(L),len(links),0)
    for i,v0 in enumerate(roots):
        put(1,2,('-1'if i==t1 else '0'if i==t0 else decimal(-v0)),1)
    for row in links:put(*row)
    put(*range(N))
    for h in range(5):
        for q in B:put(decimal(q[h]),0)
        for l in range(len(L)):
            for q in B1:put(decimal(-q[h])if l==t1 else 0,0)
    put(len(grid))
    for u,v in grid:put(Fraction(u),0,Fraction(v),0)
    result=subprocess.check_output([str(exe)],input=''.join(a).encode('ascii'),cwd=root)
    V=[R(row.split()[0].replace('@','e'))for row in result.decode('ascii').splitlines()]
    assert len(V)==N
    E=[Jet(V[i::size])for i in range(size)]
    d=apply(M0,E[:m]);Y=E[m:]
    for i,u in enumerate(d):Y[t0*m+i]+=u
    return Y
def project(z,d,h,point,n,dps,sign,speed):
    labels=list(h['powers']);ids,idx,M=lift(d,h)
    den=[poly(parse(s).num,z)for s in labels]
    poles=[complex(r)for p in den for r in as_poly(p.coeffs()).complex_roots()]
    raw=[]
    def add(*v):raw.append(' '.join(map(str,v))+'\n')
    R0=[]
    for c,row in enumerate(h['rows']):
        for i,j,a,r in row:
            for u in range(5-j):R0.append((idx[i,u],c*5+j+u,r,a))
    add(max(256,4*dps),n,len(ids),30,len(h['denominator'])-1,len(labels),sum(map(len,M)),len(R0))
    for s,p in zip(labels,den):
        a=p.coeffs()
        add(h['powers'][s],len(a),*a)
    for i,row in enumerate(M):
        for v,s,c in row:
            h0=round(float(c)*2)
            assert h0==2*c
            add(i,v,labels.index(s),h0)
    for i,j,r,a in R0:add(i,j,len(r),*r,len(a),*a)
    add(*sorted(range(len(ids)),key=lambda i:ids[i][1]))
    P=[]
    for j in (0,1,5):P+=local_t(j,R(z),R(point),n,dps,speed)
    for i,j in ids:add(decimal(P[i][j]),0)
    for side in (0,1):
        path=segment(poles,point,side,sign,speed)
        add(len(path))
        for a,b in path:
            add(*(Fraction(t)for t in (a.real,a.imag,b.real,b.imag)))
    return ''.join(raw).encode('ascii')
def run(n=52,dps=70,sign=-1,num=1,den=2,speed=.48):
    if not exe.exists()or exe.stat().st_mtime_ns<(root/'src/v20fourw_fast.cpp').stat().st_mtime_ns:
        compile_local()
    st=time.monotonic()
    ctx.dps=dps;ctx.cap=5
    a=Q(num,den);z=R(a)
    d,h=section(a)
    point=.5
    if float(z)>.60:point=1.12/(1+float((1-z).sqrt()))-.12
    if min(abs(point-complex(r))for s in h['powers']
           for r in as_poly(poly(parse(s).num,a).coeffs()).complex_roots())<1.e-4:point+=.001*(1-point)
    arg=project(a,d,h,point,n,dps,sign,speed)
    print('anchor',a,len(arg),time.monotonic()-st,flush=True)
    output=subprocess.check_output([str(exe)],input=arg,cwd=root)
    out=[C(*(R(t.replace('@','e'))for t in row.split()))for row in output.decode('ascii').splitlines()]
    assert len(out)==60
    V=[u-l for l,u in zip(out[:30],out[30:])]
    ctx.cap=5;b=Jet([0,1])
    pref=(-2*R.const_euler()*b).exp()/(1+b)/(2+2*b).gamma()
    raw=[Jet([q.real for q in V[i:i+5]])*pref for i in range(0,30,5)]
    result=dict(z=str(a),point=point,n=n,dps=dps,sign=sign,speed=speed,colors=basis,powers=[-2,-1,0,1,2],
        dimension=h['dimension'],max_imag=max(float(abs(u.imag).upper())for u in V),
        raw=[[v[j].mid().str(32,radius=False)for j in range(5)]for v in raw])
    print('done',time.monotonic()-st,result,flush=True)
    (root/f'results/v20fourw_fast_{num}_{den}_{n}.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf-8')
    return result
if __name__=='__main__':run(*map(int,sys.argv[1:]))
