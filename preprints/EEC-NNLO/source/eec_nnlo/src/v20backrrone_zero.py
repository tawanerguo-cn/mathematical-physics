"""Central three-spectator kernels with no inverse plus-component sum.
Exchange the two null directions. The bulk then has no transverse scale.
Only simple and double rapidity residues times the reflected logarithms survive.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(852)
from v20backrrone_gamma import *
from v20backgap12_pre import perms,permute,vec
from v20backgap12_gauss import families,tag
from v20backrad_ib import reduce
from v20backrrone_02 import monomial
from itertools import permutations

free=(1,2)
# Each normalized C_{ij} and each B sum in the ordered chart.
F=(6,10,12,14,22,26,28,30)
def reps(t):
    # u_i=X_i/v_i, v=(1,r,r*s). The A and B powers have been interchanged.
    fac=[0]*len(F)
    x,y,z,u,v=0,0,0,0,0
    for k,q in enumerate(t[:7],1):
        if not q:continue
        if k in (2,4):u+=q
        if k==4:v+=q
        if k==6:u+=q
        if k not in (1,2,4):fac[F.index(16+2*k)]+=q
    for k,q in enumerate(t[14:],1):
        if not q:continue
        code=7-k if k!=7 else 7
        assert code in (3,5,6,7)
        if code in (3,5,7):u-=q
        if code in (5,6,7):v-=q
        fac[F.index(2*code)]+=q
    v0=(0,0,0,0,0,0,u,v,*fac)
    tab=Counter({v0:1})
    for k,q in enumerate(t[7:14],1):
        assert q>=0
        for j in range(q):
            nxt=Counter()
            for d,n in tab.items():
                for a,flag in enumerate(vec[k]):
                    if flag:
                        h=list(d);h[a]+=1;h[6]-=int(a>=1);h[7]-=int(a==2)
                        nxt[tuple(h)]+=n
            tab=nxt
    return tab

@cache
def factors(gap):
    # [[X,Y,Z,g12,g13,g23,r,s,p=(1+free),a,c]]
    tab={}
    for key in F:
        T=raw((1,2),key).pop((0,0))
        lead=[0]*11
        if gap==1: # r free, s set to 0
            if key==6:lead[10]=1
            if key in (10,12,14):lead[2]=1
            if key in (14,22,30):lead[8]=1
        else: # s free, r set to 0
            if key==6:lead[1]=1
            if key==10:lead[2]=1
            if key==12:lead[10]=1
            if key==14:lead[9]=1
            if key==28:lead[8]=1
        tab[key]=(tuple(lead),tuple((d+(0,0,0),v)for d,v in T.items()if d[8-gap]))
    return tab
@cache
def extract(h,gap):
    z=8-gap
    if h[z]>0:return {}
    out=Counter({h[:8]+(0,0,0):1})
    for i,n in zip(F,h[8:]):
        if not n:continue
        l,W=factors(gap)[i]
        S=Counter({mult(l,n):1})
        prev=S.copy()
        for j in range(1,-h[z]+1):
            nex=Counter()
            for d,v in prev.items():
                for t,w in W:
                    if d[z]+t[z]+h[z]<=0:nex[plus(d,minus(t,l))]+=v*w
            q=monomial(n,j)
            if not q:break
            for d,v in nex.items():S[d]+=q*v
            prev=nex
        out=Counter({v:c for v,c in prod_terms(out,S,z).items()if c})
    return {d[:6]+(d[5+gap],)+d[8:]:v for d,v in out.items()if d[z]==0}

def prod_terms(P,Q,z):
    U=Counter()
    for d,v in P.items():
        for t,w in Q.items():
            if d[z]+t[z]<=0:U[plus(d,t)]+=v*w
    return U

@cache
def origin(h):
    # h from gap 1. Only C12 and (1+r) remain at the origin.
    x,y,z,g,l,t,v,p,a,c=h
    assert not a
    D=Counter()
    for j in range(-v+1):
        for q in range((-v-j)//2+1):
            r=-v-j-2*q
            coef=monomial(p,j)*monomial(c,r+q)*comb(r+q,r)*(-1)**r
            if coef:D[x+q,y+c-r-q,z,g+r,l,t]+=coef
    return D

def assemble(rows):
    T=defaultdict(lambda:P([]))
    Q0=defaultdict(lambda:P([]))
    for col,t,p in rows:
        if min(t[7:14])<0:continue
        for i,a in enumerate(perms):
            tt=permute(t,a)
            for d,m in reps(tt).items():
                X=extract(d,1)
                for h,w in X.items():
                    for e,n in origin(h).items():Q0[col,e]+=p*(m*w*n)
                    if a[0]<a[1]:T[col,1,h]+=p*(m*w)
                if a[1]<a[3]:
                    for h,w in extract(d,2).items():T[col,2,h]+=p*(m*w)
    return [(c,g,h,p)for (c,g,h),p in T.items()if p]+[(c,0,h,p)for (c,h),p in Q0.items()if p]

def prep(k,dim=6):
    out={}
    for f,X in families(k).items():
        if len(f)!=dim-1:continue
        n=sum(min(t[7:14])>=0 for c,t,p in X)
        if not n:continue
        L=assemble(X);out[tag(f)]=L
        print(k,tag(f),n,len(L),Counter(g for _,g,_,_ in L),
            max((h[3]+h[4]if g==2 else h[4]+h[5]for c,g,h,p in L),default=0),flush=True)
    return out
if __name__=='__main__' and '--count'in sys.argv:
    for dim in (6,5,4):prep(2,dim)

@cache
def innerC(x,y,v,p,c):
    assert min(x,y)>=0
    val=P([])
    # Y=(C+r)/(1+r)-rX, then integrate X^x*C^c with a logarithmic X insertion.
    for j in range(y+1):
        for l in range(y-j+1):
            if c+l>=0:continue
            i=x+j;u=v+y-l
            h=at(bubble(i,c+l,1,0),1)
            t=high.beta(u,0,2+2*i-p+y-j-u,2)
            val+=(-1)**j*comb(y,j)*comb(y-j,l)*jet(h*t)
    return val

@cache
def single(gap,h):
    x,y,z,g,l,t,r,p,a,c=h
    val=P([])
    if gap==1: # D2=0. Need the log insertion in the C-only inner loop.
        assert not a
        for (dz,ds,dx,dy),w in spins(l,t,g):
            if z+dz>=0:continue
            m=x+y+c+ds
            q=at(outer(z+dz,m),0)
            T=innerC(x+dx,y+dy,r,p,c)+innerC(y+dy,x+dx,-r-p-2*c,p,c)
            val+=jet(w*q*T/2)
    else: # D1=0. The isolated vector must carry log X_1.
        for (dz,ds,dx,dy),w in spins(g,l,t):
            assert x+dz>=0
            m=y+z+c+a+ds
            q=at(outer(x+dz,m,1,0),1)
            T=P([])
            for key,n in reduce(y+dx,z+dy,r,p,a,c).items():
                T+=n*high.inner(*key,False)[0]
            val+=jet(w*q*T)
    return val

@cache
def double(h):
    x,y,z,g,l,t=h
    val=P([])
    for (dz,ds,dx,dy),w in spins(l,t,g):
        def moment(u,v):
            return at(mul(bubble(x+dx,y+dy,u,v),outer(z+dz,x+y+ds,-u-v,u+v)),2)
        val+=jet(w*(moment(1,0)-(moment(1,-1)+moment(0,1))/2))
    return val

def solve(table):
    out=[]
    for x,y in ((0,0),(1,0),(-1,0),(0,1)):
        zetas(x,y)
        for f in (double,single,innerC):f.cache_clear()
        T=defaultdict(lambda:P([]))
        for key,L in table.items():
            for col,g,h,p in L:
                val=single(g,h)if g else double(h)
                T[key,col]+=jet(p*val)
        out.append(T)
    res={}
    for key in table:
        res[key]={name:{str(j-4):str(convert([T[key,i][j]for T in out]))for j in range(5)}
            for i,name in enumerate(colors)}
    return res

def run(k,dim):
    T=prep(k,dim)
    ans=solve(T)
    for key,t in ans.items():print(key,{n:w['-4']for n,w in t.items()if w['-4']!='0'},flush=True)
    (results/f'v20backrrone_zero_{k}_{dim}.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
if __name__=='__main__'and '--count'not in sys.argv:
    for k in (2,3):
        for d in map(int,sys.argv[1:]or [6,5,4]):run(k,d)
