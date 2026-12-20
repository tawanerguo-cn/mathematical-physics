"""Five-component lift. The q derivative requires the S^1 Laurent coefficient."""
from v20backneg5_period import *
from v20backneg5_der import save_der,check
from v20rvjet_acomp import compress
from v20rvjet_apush import parts
from v20rvjet_rat import eye
from v20backgap01_logsolve import lift5
from functools import lru_cache
from flint import ctx
ctx.cap=24
def cv9(q):
    k=next(i for i,a in enumerate(q.v.coeffs())if a)
    assert k<=3
    return Series(([Q(0)]*(3-k))+q.u.coeffs(),prec=9)/Series(q.v.coeffs()[k:],prec=9)
def read5(u,tag,deep):
    if not deep:yield from rows(u,tag);return
    from v20backneg_eval import data
    from v20backneg5_data import identify
    for profile,c,nu,l,h,p in data(u,deep=True):
        ix=identify(u,profile)
        if ix is None or ix[0]not in tag:continue
        yield ix[0],ix[1],c,tuple(k+1 for k in nu),l,h,p
def loc(deep):
    return 'deep'if deep else 'der'
def file5(deep,suffix):
    return results/f'v20backneg5_{loc(deep)}{suffix}.jsonl.gz'
class Axis9(BoxEuler):
    def __init__(self,M,stage=1):
        self.M=[None]*3
        self.M[stage]=[mat(lift(U,5))for U in M]
    @lru_cache(None)
    def coeff(self,stage,i,n):
        M=self.M[stage];d=M[0].nrows()
        W=M[i]if n<0 else sum(M,Mat(d,d))
        D=-eye(d)/Q(n+1)
        tab=defaultdict(lambda:[Q(0)]*9)
        for j in range(1,9):
            for l,V in enumerate(M):
                if l==i:continue
                for a,row in enumerate((D*V).tolist()):
                    for k,v in enumerate(row):
                        if v:tab[a,l,k][j]=v
            D=-D*W/Q(n+1)
        g=defaultdict(list)
        for (a,l,k),v in tab.items():g[a].append((l,k,Series(v,prec=9)))
        return g
    @lru_cache(None)
    def one(self,stage,i,n,k):
        if n==-1:
            d=self.M[stage][0].nrows()
            return {(i*d+k,(0,)*(6-3*stage)):Series([1],prec=9)}
        return super().one(stage,i,n,k)

@cache
def coef9(a,f,l):
    q,g=gamma(((f,0),(l-f,-1)))
    x0=-P([0,1])
    return [(k,i,j,cv9(q*R(x.u(x0),x.v(x0))))for (k,i,j),x in euler(0,a-1,l-a-1,-f).items()]
def run_x(deep):
    path=file5(deep,'x')
    if path.exists():return
    st=monotonic()
    E=Axis9(connection(5)[0][2:])
    src=defaultdict(dict);cnt=Counter()
    for tag,d,col,v,l,(w0,w1),poly in read5(2,'B',deep):
        cnt[tag,d]+=1
        a,p,r,z,f=v
        if z<p:a,f,p,z=f,a,z,p
        j,k=(w1,w0)if d else(w0,w1)
        ext=j,k+sum(v)-r-2*l,2*l-sum(v)
        M=a+f-l
        Y=Series(poly.coeffs(),prec=9)
        for m,i,h,t in coef9(a,f,l):
            ex=(p+z+2*M-1+2*h,r-1+i,p+M-1+h,z+M-1+h,-a-i-h,-f-i-h)
            addterm(src[ext],(ex,m,col),t*Y)
    print('initial x',len(src),cnt,usage(),round(monotonic()-st,2),flush=True)
    tmp=path.with_suffix('.part')
    with gzip.GzipFile(tmp,'wb',compresslevel=2,mtime=0)as out:
        for j,ex in enumerate(sorted(src,key=lambda a:-len(src[a]))):
            Y=grouped(1,E,src.pop(ex),False)
            block=[[p,k,c,list(map(str,v.coeffs()))]for (p,k,c),v in Y.items()if v.length()]
            out.write((json.dumps([ex,block],separators=(',',':'))+'\n').encode())
            if j%50==0:print('x',j,len(block),round(monotonic()-st,2),usage(),flush=True)
    tmp.replace(path)
    path.with_suffix('.counts').write_text(json.dumps([[k,v]for k,v in cnt.items()]),encoding='utf8')
    E.clear()
def run_z(deep):
    path=file5(deep,'z')
    if path.exists():return
    st=monotonic()
    E=Axis9(connection(2)[1][2:])
    ans={}
    with gzip.open(file5(deep,'x'),'rt',encoding='utf8')as src:
        for j,rec in enumerate(src):
            ex,data=json.loads(rec)
            table=[(tuple(p),i,c,Series(list(map(Q,v)),prec=9))for p,i,c,v in data]
            for (idx,dp),v in E.reduce(1,(*ex,0),0).items():
                rz,oz=divmod(idx,5)
                assert rz<3
                for p,i,c,w in table:
                    rx,rem=divmod(i,10);ox,k=divmod(rem,2)
                    if ox+oz>4:continue
                    i0=(ox+oz)*24+(rx*2+k)*3+rz
                    h=w*v
                    if h.length():
                        addterm(ans,((p[0]+dp[0],p[1]+dp[1],p[2]+dp[2]),i0,(oz,c)),h)
            if j%50==0:print('z',j,len(ans),round(monotonic()-st,2),usage(),flush=True)
    E.clear()
    tab=compress(ans,2)
    print('z compressed',len(tab),round(monotonic()-st,2),usage(),flush=True)
    with gzip.GzipFile(path,'wb',compresslevel=2,mtime=0)as out:
        for (p,k,(oz,c)),v in tab.items():
            out.write((json.dumps([p,k,oz,c,list(map(str,v.coeffs()))],separators=(',',':'))+'\n').encode())
def run_t(e,deep):
    path=file5(deep,f't{e}')
    if path.exists():return
    src={}
    with gzip.open(file5(deep,'z'),'rt',encoding='utf8')as raw:
        for rec in raw:
            p,k,oz,c,v=json.loads(rec)
            addterm(src,(tuple(p),k,c),Series(list(map(Q,v)),prec=9)*(e-1)**oz)
    E=Axis9(connection(e)[3],2)
    tab=grouped(2,E,src,False)
    print('t',e,summary(tab),flush=True)
    with gzip.GzipFile(path,'wb',compresslevel=2,mtime=0)as out:
        for (p,i,c),v in tab.items():
            assert not p
            out.write((json.dumps([i,c,list(map(str,v.coeffs()))],separators=(',',':'))+'\n').encode())
    E.clear()
def prep(deep):
    run_x(deep)
    run_z(deep)
    for e in (5,-5,3):run_t(e,deep)
if __name__=='__main__':
    install(850)
    prep('--deep'in sys.argv)

