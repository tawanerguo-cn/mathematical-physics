"""Mirror transfer between central families. Only the logarithmic difference is evaluated here."""
from v20rfseven_guard import install
if __name__=='__main__':install(853)
from v20backrrone_zero import *
from v20backrrone_02 import residue
from v20backgap12_pre import perms,permute
import v20backrrone_zero as Z0
import gzip

F1=F+(7,11,13,15)
def source(t):
    # Mirrored powers of v=(1,r,rs), X_i/v_i and C_ij.
    base=t[:7]+(0,)*7+t[14:]
    d,=reps(base)
    h=list(d+(0,)*4)
    for i,n in enumerate(t[7:14],1):
        if not n:continue
        if i>=2:h[6]-=n
        if i>=4:h[7]-=n
        if i in (1,2,4):h[i.bit_length()-1]+=n
        else:h[8+F1.index(1+2*i)]+=n
    return tuple(h)

@cache
def leading(gap):
    P=factors(gap).copy()
    for m in F1[-4:]:
        A=raw(free,m)[0,0]
        i=(9 if m==7 else 2)if gap==1 else (1 if m==7 else 2 if m==11 else 9)
        P[m]=tuple(int(j==i)for j in range(11)),tuple((d+(0,0,0),n)for d,n in A.items()if d[8-gap])
    return P

@lru_cache(16000)
def on_gap(h,gap):
    z=8-gap
    if h[z]>0:return {}
    out=Counter({h[:8]+(0,0,0):1})
    for i,n in zip(F1,h[8:]):
        if not n:continue
        l,W=leading(gap)[i]
        S=Counter({mult(l,n):1})
        prev=S.copy()
        for j in range(1,-h[z]+1):
            nex=Counter()
            for d,v in prev.items():
                for t,w in W:
                    if d[z]+t[z]<=-h[z]:nex[plus(d,minus(t,l))]+=v*w
            q=monomial(n,j)
            if not q:break
            for d,v in nex.items():S[d]+=q*v
            prev=nex
        out=Counter({v:c for v,c in prod_terms(out,S,z).items()if c})
    return {d[:6]+(d[5+gap],)+d[8:]:v for d,v in out.items()if d[z]==0}

@cache
def endpoint(h):
    x,y,z,g,l,t,v,p,a,c=h
    D=Counter()
    for i in range(-v+1):
        for d,n in origin((x+i,y+a-i,z,g,l,t,v+i,p,0,c)).items():
            D[d]+=monomial(a,i)*n
    return {d:n for d,n in D.items()if n}
def select(t):
    return 0<sum(x<0 for x in t[7:14])<sum(x<0 for x in t[:7])

def mirror_terms(rows,force=False):
    T=defaultdict(lambda:P([]))
    for col,t,p in rows:
        if not force and not select(t):continue
        for a in perms:
            d=source(permute(t,a))
            H=on_gap(d,1)
            D=Counter();E=Counter()
            for h,w in H.items():
                for e,n in endpoint(h).items():D[e]+=n*w
                if a[0]<a[1]:T[col,1,h]+=p*w
            for h,w in on_gap(d,2).items():
                x,y,z,g,l,s,*rest=h
                v=(y,z,x,s,g,l,*rest)
                for (y,z,x,s,g,l),n in endpoint(v).items():E[x,y,z,g,l,s]+=n*w
                if a[1]<a[3]:T[col,2,h]+=p*w
            assert D==E,(d,D,E)
            for e,n in D.items():T[col,0,e]+=p*n
    return [(c,g,h,p)for (c,g,h),p in T.items()if p]

@cache
def separated(x,y,v,p,a,c):
    T=Counter()
    def put(x,y,v,p,a,c,w=1):
        for h,z in separated(x,y,v,p,a,c).items():T[h]+=w*z
    if c>0:
        put(x,y,v,p+1,a+1,c-1)
        put(x,y,v+1,p,a,c-1,-1)
    elif a>0:
        put(x,y+1,v,p,a-1,c)
        put(x+1,y,v+1,p,a-1,c)
    elif a<0 and c<0:
        put(x,y,v-1,p+1,a+1,c)
        put(x,y,v-1,p,a,c+1,-1)
    else:T['A'if a else 'C'if c else 'G',-x,-y,-a-c,v,p]=1
    return {h:w for h,w in T.items()if w}
def split_terms(tab):
    A=defaultdict(lambda:P([]));S=defaultdict(lambda:P([]))
    for col,gap,h,num in tab:
        if not gap:
            S[col,0,h]+=num
            continue
        x,y,z,g,l,t,v,p,a,c=h
        if gap==2:x,y,z,g,l,t=y,z,x,t,g,l
        sign=1 if gap==2 else -1
        for (dz,ds,dx,dy),w in spins(l,t,g):
            q=jet(num*w*sign)
            m=x+y+c+a+ds
            u=(z+dz,m,x+dx,y+dy,v,p,a,c)
            S[col,1,u]+=q
            if z+dz>=0:continue
            for key,n in separated(x+dx,y+dy,v,p,a,c).items():
                if key[0]=='G':
                    S[col,2,(z+dz,m,*key[1:])]+=q*n
                else:A[col,key[0],z+dz,m,*key[1:]]+=q*(2*n)
    return ({k:v for k,v in A.items()if v},{k:v for k,v in S.items()if v})

def prepare():
    ids={};L=[];S=[];counts=[]
    def ident(k,d,f,c):return ids.setdefault((k,d,tag(f),c),len(ids))
    for k in (3,2):
        for f,rows in sorted(families(k).items()):
            if len(f)not in (4,5):continue
            n=sum(select(t)for col,t,p in rows)
            if not n:continue
            d=len(f)+1
            counts.append((k,d,tag(f),n))
            for col,t,p in rows:
                if select(t):ident(k,d,f,col)
            tab=mirror_terms(rows)
            W,A=split_terms(tab)
            print(k,d,tag(f),n,len(tab),len(W),len(A),flush=True)
            for (col,*h),q in W.items():
                L.append([ident(k,d,f,col),*h,coefficients(q)])
            for (col,typ,h),q in A.items():
                S.append([ident(k,d,f,col),typ,h,coefficients(q)])
    def save(key,T):
        (results/f'v20backrrone_flip{key}.json').write_text(json.dumps(T,separators=(',',':'))+'\n',encoding='utf8')
    save('log',L)
    save('small',S)
    save('data',dict(ids=list(ids),counts=counts))
    print('log',len(L),'small',len(S),'ids',len(ids))
if __name__=='__main__':prepare()
