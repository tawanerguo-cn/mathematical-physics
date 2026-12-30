"""Central S=(1,2,3) on XY. Two independent inner integrations and a coupled t system."""
from v20backneg5_simple import *
from v20backgap01_logsolve import lift5,invlift,regular,mat,vert
from v20backgap01_energy import push
from v20rvjet_astage import grouped
from v20rvjet_apush import BoxEuler,addterm
from v20rvjet_afinal import split,assemble
from v20rvjet_rat import Mat
from v20backgap01_log import S
from v20rvjet_period import word
from v20rvjet_aweight import cv
from v20rvjet_can import kron
from itertools import product

def connection(e):
    # Contributions from t,1-t,x,1-x,P,Q. Auxiliary regulator
    # (t(1-t)x(1-x)/(P Q))^(S*b), q=(e-1)S.
    I=s.eye(2);A=s.diag(0,1);B=s.Matrix([[0,0],[1,-1]])
    U=I*(1+S)+B;P=-I*S-A-B
    Y=[I*(2+S)+2*B,I*S+A,U,U,P,P]
    q=S*(e-1)
    a=-1+q;c=1+q
    # z^(a*b) (1-z)^(c*b) (1-tz)^(-2b)
    # pushed z moments use 0,1,1/t poles. Retain all three components here.
    Z=[s.Matrix([[m]])for m in [0,0,a,c,-2,0]]
    F=[v[:3,:3]for v in push(Z)]
    J=[kron(u,s.eye(3))+kron(s.eye(8),v)for u,v in zip(push(Y),F)]
    return Y,Z,F,J
def info():
    from fractions import Fraction
    for e in (5,-5):
        A,B,F,J=connection(e)
        for z in [A[2],B[2],*J[:2]]:
            print(e,z.rows,'null',z.subs(S,0).rank(),flush=True)
            if z.rows>3:
                print('eigs',{str(k):n for k,n in z.eigenvals().items()},flush=True)
if __name__=='__main__':
    install(850)
    info()


@cache
def Bcoef(a,f,l):
    q,g=gamma(((f,0),(l-f,-1)))
    # (1-theta)^(a+f-L) * 2F1(a,f;L;theta)
    return [(k,i,j,cv(q*R(x.u(-P([0,1])),x.v(-P([0,1])))))for (k,i,j),x in euler(0,a-1,l-a-1,-f).items()]
def input_table(limit=0):
    T={};counts=Counter()
    for idx,(tag,d,col,v,l,(w0,w1),poly) in enumerate(rows(2,'B')):
        if limit and idx>=limit:break
        counts[tag,d]+=1
        a,p,r,z,f=v
        if z<p:a,f,p,z=f,a,z,p
        # t=p'+z', x=p'/t, P=1-tx, Q=1-t(1-x).
        # z0=1-tau. Its rates are -1+q,1+q on z0,1-z0.
        j,k=(w1,w0)if d else(w0,w1)
        ext=(j,k+sum(v)-r-2*l,2*l-sum(v))
        M=a+f-l
        Y=Series(poly.coeffs(),prec=8)
        for m,i,h,t in Bcoef(a,f,l):
            # theta^i (1-theta)^h
            ex=(p+z+2*M-1+2*h,r-1+i,p+M-1+h,z+M-1+h,-a-i-h,-f-i-h)
            key=ex,m,(ext,col)
            addterm(T,key,t*Y)
    return counts,{key:v for key,v in T.items()if v.length()}
def summary(tab):
    return len(tab),Counter(t.valuation()for t in tab.values()if t.length()),usage()


def lift(M,dim=4):
    B=M.subs(S,0)
    W=M.diff(S)
    return kron(s.eye(dim),B)+kron(s.Matrix(dim,dim,lambda i,j:int(i+1==j)),W)
class Ev(BoxEuler):
    def __init__(self,A,stage=1):
        self.M=[None]*3
        self.M[stage]=[mat(lift(x))for x in A]

def xprepare(n=0,limit=0):
    import gc
    st=monotonic()
    U=connection(5)[0]
    E=Ev(U[2:])
    counts,T=input_table(limit)
    print('initial',len(T),summary(T),round(monotonic()-st,2),flush=True)
    src=defaultdict(dict)
    for key,v in T.items():
        p,i,(ext,c)=key
        src[ext][key]=Series(v.coeffs(),prec=8)
    del T
    order=sorted(src,key=lambda a:-len(src[a]))
    count=0
    print('keys',len(src),flush=True)
    path=results/'v20backneg5_axis.gz'
    if n:path=results/'v20backneg5_probe.gz'
    with gzip.GzipFile(path,'wb',compresslevel=2,mtime=0)as out:
        for j,ex in enumerate(order[:n]if n else order):
            tab=src.pop(ex)
            Y=grouped(1,E,tab,False)
            block=[[p,k,c,list(map(str,v.coeffs()))]for (p,k,(_,c)),v in Y.items()if v.length()]
            out.write((json.dumps([ex,block],separators=(',',':'))+'\n').encode())
            count+=len(block)
            if j%30==0:print(j,len(tab),len(block),count,round(monotonic()-st,2),usage(),flush=True)
    print('x',count,round(monotonic()-st,2),usage(),flush=True)
    E.clear()
    return counts

def inputs(n=0):
    path=results/('v20backneg5_probe.gz'if n else 'v20backneg5_axis.gz')
    with gzip.open(path,'rt',encoding='utf8')as f:
        for row in f:
            ex,data=json.loads(row)
            yield tuple(ex),[(tuple(p),i,c,Series(list(map(Q,v)),prec=8))for p,i,c,v in data]
def after_z(e,n=0):
    from v20rvjet_acomp import compress
    Y,Z,F,J=connection(e)
    E=Ev(Z[2:])
    ans={}
    st=monotonic()
    for j,(ex,tab)in enumerate(inputs(n)):
        D=E.reduce(1,(*ex,0),0)
        for (idx,dp),v in D.items():
            rz,ordz=divmod(idx,4)
            assert rz<3
            for p,i,c,w in tab:
                rx,rem=divmod(i,8)
                ordx,k=divmod(rem,2)
                if ordx+ordz>3:continue
                i0=(ordx+ordz)*24+(rx*2+k)*3+rz
                val=v*w
                if val.length():addterm(ans,(tuple(a+b for a,b in zip(p,dp)),i0,c),val)
        if j%30==0:print('Z',j,len(tab),len(D),len(ans),round(monotonic()-st,2),usage(),flush=True)
    E.clear()
    v=compress(ans,2)
    print('zfinal',len(v),round(monotonic()-st,2),usage(),flush=True)
    return v


def stash(e,tag,U):
    name=results/f'v20backneg5_{tag}{e}.jsonl.gz'
    with gzip.GzipFile(name,'wb',compresslevel=2,mtime=0)as out:
        for (p,i,c),v in U.items():
            if v.length():out.write((json.dumps([p,i,c,list(map(str,v.coeffs()))],separators=(',',':'))+'\n').encode())
def load(e,tag):
    name=results/f'v20backneg5_{tag}{e}.jsonl.gz'
    with gzip.open(name,'rt',encoding='utf8')as f:
        Y={}
        for row in f:
            p,i,c,v=json.loads(row)
            Y[tuple(p),i,c]=Series(list(map(Q,v)),prec=8)
    return Y

def prepare(e):
    if (results/f'v20backneg5_z{e}.jsonl.gz').exists():T=load(e,'z')
    else:
        T=after_z(e)
        stash(e,'z',T)
    print('before t',summary(T),[(min(u),max(u))for u in zip(*(p for p,i,c in T))],flush=True)
    R=Ev(connection(e)[-1],2)
    U=grouped(2,R,T,True)
    R.clear()
    print('final',summary(U),flush=True)
    stash(e,'last',U)
    return U
