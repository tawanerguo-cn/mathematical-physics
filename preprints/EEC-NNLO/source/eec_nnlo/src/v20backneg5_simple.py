"""Four simple energy profiles of the 5-line negative-twist RV faces."""
from v20backneg5_data import *
from v20rvjet_rat import b,R,reg,put,gamma,combine,norm,beta,Series
from v20backneg_euler import euler,integrate
from v20rvjet_aweight import cv
from math import comb
import sympy as s

@cache
def cross(m,n,sign):
    out=[]
    for i in range(1,m+1):
        out.append((True,i,comb(m+n-i-1,m-i)*((-1)**(m-i)if sign else 1)))
    for i in range(1,n+1):
        out.append((False,i,comb(m+n-i-1,n-i)*((-1)**m if sign else 1)))
    return out

def params(tag,d,v,l):
    a,p,r,z,f=v
    # Indices correspond to beta_0,1,2,3,4. L=l-b.
    if tag=='A':
        u,g=gamma(((a,0),(p,0),(l-a-p,-1)))
        w,H=beta((r+a+p-l,1),(z+f+a-l,1))
        yield (not d),0,0,(-1,-1,1,1),0,(z-1,f+a+p-l-1,-p),u*w,combine(g,H)
    elif tag=='D':
        L=a+f-l
        u,g=gamma(((a,0),(f,0),(-L,-1)))
        for first,n,t in cross(a,f,False):
            i,j=(p,z)if first else(z,p)
            w,H=beta((i+L,1),(r+j+L-n,1))
            direct=(not d)if first else bool(d)
            yields=(0,L,(-1,-1,1,2))if direct else(L,0,(-1,-1,2,1))
            yield direct,*yields,0,(r-1,j+L-1,-n),u*w*t,combine(g,H)
    elif tag=='C':
        U=l-z-f
        M=a-U
        u,g=gamma(((z,0),(f,0),(U,-1)))
        for first,n,t in cross(z,f,True):
            w,H=beta((M,1),(n-M,-1))
            if first:
                j,H1=beta((r-U,1),(p+M-n,1))
                yield (not d),M-n,n-l,(0,0,1,1),0,None,u*w*t*j,combine(g,H,H1)
            else:
                yield (not d),0,n-l,(-1,0,1,1),1,(r-U-1,p-1,M-n),u*w*t,combine(g,H)
    else:raise ValueError(tag)
@cache
def factors(tag,d,v,l):
    Y={}
    for direct,k,m,rates,kind,x,q,G in params(tag,d,v,l):
        E=euler(kind,*x)if x else {(0,0,0):R(1)}
        for (slot,i,j),a in E.items():
            put(Y,(direct,k+i,m+j,rates,kind,slot,G),q*a)
    return tuple((*key,cv(v))for key,v in Y.items()if v)

def accumulate(u,select='ACD',prec=6):
    start=monotonic()
    T={};count=Counter()
    for tag,d,c,v,l,(a,h),p in rows(u,select):
        count[tag,d]+=1
        y=Series(p.coeffs(),prec=prec)
        for direct,i,j,rates,kind,slot,G,v0 in factors(tag,d,v,l):
            m,n=(a,h)if direct else(h,a)
            key=(c,tag,i+m,j+n,rates,kind,slot,G)
            T[key]=T.get(key,0)+v0*y
    T={k:v for k,v in T.items()if v.length()}
    print('raw',u,count,'after first',len(T),Counter((k[1],v.valuation())for k,v in T.items()),round(monotonic()-start,2),usage(),flush=True)
    return count,T

@cache
def norm_series(G):
    A,g=norm()
    Y=combine(G,g)
    return [(sum((-1)**i*reg(Y)[n-i]for i in range(n+1))/2).expand()for n in range(6)]
@cache
def outer_row(i,j,rates,kind,slot,G,top):
    # b times the last Euler integral.
    T=integrate(kind,slot,(i,j),rates,top)
    h=norm_series(G)
    return {d:[s.expand(sum(h[n-m]*T.get((d,m-1),s.S.Zero)for m in range(n+1)))for n in range(top+2)]for d in [-1,0]}
def total(T):
    start=monotonic()
    ans=defaultdict(lambda:s.S.Zero)
    for (c,tag,i,j,rates,kind,slot,G),v in T.items():
        val=v.valuation();top=4-val
        if top< -1:continue
        w=outer_row(i,j,rates,kind,slot,G,top)
        for a,g in enumerate(v.coeffs()):
            if not g or a>5:continue
            s0=s.Rational(str(g))
            for d,V in w.items():
                for n,p in enumerate(V[:6-a]):
                    if p:ans[tag,c,n+a-6,-d]+=p*s0
    out={k:s.expand(v)for k,v in ans.items()if s.expand(v)}
    print('total',len(T),len(out),Counter((key[0],key[2],key[3])for key in out),round(monotonic()-start,2),usage(),flush=True)
    return out
def save(u,count,out,part='simple'):
    d=dict(u=u,count=[[list(k),v]for k,v in count.items()],parts=[[*k,str(v)]for k,v in sorted(out.items())])
    S=defaultdict(lambda:s.S.Zero)
    for (tag,c,j,a),v in out.items():S[c,j,a]+=v
    d['rows']=[[*k,str(s.expand(v))]for k,v in sorted(S.items())if s.expand(v)]
    f=results/f'v20backneg5_{u}{part}.json'
    f.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('wrote',f.name,len(d['rows']),flush=True)
    return d
def compute(u):
    count,T=accumulate(u)
    out=total(T)
    return save(u,count,out,''if u==1 else 'simple')
if __name__=='__main__':
    install(845)
    for u in list(map(int,sys.argv[1:]))or [1,2]:compute(u)
