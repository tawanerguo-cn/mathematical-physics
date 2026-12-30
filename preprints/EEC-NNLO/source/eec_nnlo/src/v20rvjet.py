"""Small-angle z^(-1+3b) projection of every bare RV row with a 1+3 denominator partition."""
from v20rv_fp import *
from v20rv_run import point
from v20rv_wide import nodes
import sys
from multiprocessing import Pool
configs=[(16,'0.024',14,8,118),(22,'0.016',19,10,155)]
folder=root/'results/v20rvjet_points'
def boxes(b,M,taps,N):
    den,num,rec=params(b)
    out=defaultdict(lambda:C(0))
    for t,w,n,slope,pair in nodes(b,M,taps,15.5):
        v=fastbases(b,t,N)
        v1=[sum(f(t)*a for f,a in zip(row,v))/d(t)for d,row in rec]
        for i in range(3):
            s=t+int(i==0)
            W=v1 if i==0 else v
            V=gamma_shape(t,b,i)[1]*w/den(s)
            for col in colors:
                a=V*sum(num[j,i,col](s)*W[j]for j in range(5))
                out[col]+=2*a.real if pair else a
    scale=b.gamma()**2*(2*b).rgamma()*norm(b)
    return {c:v*scale for c,v in out.items()}

def bubbles(b,T,M,taps):
    v=nonbox_mb(b,T)
    out=defaultdict(lambda:C(0))
    def add(t,w):
        for i,D in v(t).items():
            u=w*gamma_shape(t,b,i)[1]
            for c,x in D.items():out[c]+=u*x
    for left,right in [(0,.25),(.25,.75),(.75,1.75),(1.75,3.75),(3.75,7.75),(7.75,15.75)]:
        for k in range(M):
            r,w=arb.legendre_p_root(M,k,weight=True)
            for sign in (1,-1):
                t=C('3.70',sign*((right-left)*r+right+left)/2)
                add(t,w*(right-left)/(4*C.pi()))
    for slope in [4,5,6]:
        for n in [2,3]:
            for j in range(taps):
                r=b*(C(0,2*j)*C.pi()/taps).exp()/128
                add(n+slope*b+r,-r/taps)
    return out

def path(n,r,M,t,N,j):
    return folder/f'v20rvjet_n{n}_r{r}_N{N}_M{M}_t{t}_j{j}.json'
def calc(job):
    target=path(*job)
    if target.exists():return
    n,r,M,t,N,j=job
    ctx.prec=258
    b=point(n,r,j)
    out={'bubble_triangle':bubbles(b,table(),M+4,t),'box':boxes(b,M,t,N)}
    out['total']={c:out['bubble_triangle'][c]+out['box'].get(c,0)for c in allcols}
    assert all(v.is_finite()for row in out.values()for v in row.values())
    values={k:{c:[u.real.mid().str(36,radius=False),u.imag.mid().str(36,radius=False)]for c,u in row.items()}for k,row in out.items()}
    target.write_text(json.dumps(dict(job=job,values=values),indent=1)+'\n',encoding='utf-8')
def combine(n,r,M,t,N):
    ctx.prec=200
    data=[]
    for j in range(n//2+1):
        q=json.loads(path(n,r,M,t,N,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    return {k:{c:[sum(m*(b**p*C(*v[k][c])).real for b,m,v in data)/n for p in range(6,-2,-1)]for c in row}for k,row in data[0][2].items()}
def run(threads):
    folder.mkdir(exist_ok=True)
    jobs=[(*cfg,j)for cfg in configs for j in range(cfg[0]//2+1)]
    start=time.time()
    with Pool(threads)as pool:
        for i,_ in enumerate(pool.imap_unordered(calc,jobs)):
            print(i+1,len(jobs),round(time.time()-start,2),flush=True)
    low,high=[combine(*cfg)for cfg in configs]
    errs={k:{c:float(max(abs(a-b)/(1+abs(b)) for a,b in zip(low[k][c],vals)))for c,vals in row.items()}for k,row in high.items()}
    values={k:{c:[u.mid().str(24,radius=False)for u in vals]for c,vals in row.items()}for k,row in high.items()}
    print(errs,values['total'],flush=True)
    out=dict(scope='z^(-1+3b), 304 non-scaleless 1+3 rows, all measured pairs. Born bare RV, a=alpha_s/(2pi), b=-epsilon. K3q;3=16*A3,RV in the full sum.',configs=configs,powers=list(range(-6,2)),values=values,scaled=errs)
    (root/'results/v20rvjet_split.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 1)

