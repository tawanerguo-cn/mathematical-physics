"""Outer rational IBP and triangular dlog connection."""
from ex3_angular import *
from itertools import chain
STACK=ROOT/'results/ex3_stack.json'
def dlog(out,k,f,n=1):
    if f and n:
        for b,h in factors(f).items():out[k,b]+=n*h

def angular_connection(k):
    T=defaultdict(int)
    if not k:return {}
    if k[0]=='l':return {((),k[1]):1}
    _,b,f=k
    def times_log_dlog(x,y,n=1):
        if x and y:
            for a,g in factors(x).items():dlog(T,('l',a),y,g*n)
    def I(c,y,n=1):
        if c==0 or c==1:return
        times_log_dlog((1-c)/c,y,n)
    for e in [0,1]:
        times_log_dlog(lead(f,3,e),e-b,2*e-1)
    a=f.diff(3)
    if a:
        c=-f.at(3,0)/a
        I(b,a)
        I(b,b-c)
        I(c,b-c,-1)
    else:I(b,f)
    return {k:v for k,v in T.items() if v}
def angular_matrix(data):
    vec=list(dict.fromkeys(chain(*data)))
    mat={}
    for x in vec:
        row=angular_connection(x)
        for j,h in row:
            if j not in vec:vec.append(j)
        mat[x]=row
    vec.sort(key=len)
    rows=[[(vec.index(j),h,int(n)) for (j,h),n in mat[x].items()] for x in vec]
    return vec,rows
def rho_basis(mat):
    out=[]
    for i,row in enumerate(mat):
        new=defaultdict(int)
        for j,h,n in row:
            a=h.diff(2)
            if a:
                assert not a.diff(2),h
                c=-h.at(2,0)/a
                new[j,c]+=n
        out.append({k:n for k,n in new.items() if n})
    return out
def reduce_rho(data,vec,mat):
    # combine rational prefactors, integrate exact part up to endpoint values.
    r=p+q-1;s=(1-l)/(1-r*l);c=1-r
    # 1/(1-zp)=q/(1-p)
    jac=s**5*p**2*q**3*c**2/(2*(1-p)*(1-r*l)**2)
    R=[jac*data.get(k,F()) for k in vec]
    out=defaultdict(F)
    partials=[defaultdict(F) for k in vec]
    start=time.time()
    @lru_cache(maxsize=None)
    def pf(v):
        return partial(v,2)
    for i in reversed(range(len(vec))):
        if R[i]:
            for k,v in pf(R[i]).items():add(partials[i],k,v)
        terms=partials[i]
        if not terms:continue
        print('reduce',i,len(terms),time.time()-start,flush=True)
        for (b,d),u in list(terms.items()):
            if d==-1:
                add(out,('I',i,b),u)
                continue
            u=u/(d+1)
            v=(l-(b or F()))**(d+1)
            for e in [0,1]:
                m=d+1 if (b if b is not None else F())==e else 0
                if m>0:continue
                val=(2*e-1)*u*(1 if m else v.at(2,e))
                if m<0:
                    for j,f in endpoint(mat,i,e,-m).items():add(out,('E',j,e),f*val)
                else:add(out,('E',i,e),val)
            for (j,c),n in mat[i].items():
                for key,f in pf(v/(l-c)).items():add(partials[j],key,-f*n*u)
    return out
def endpoint(mat,i,e,k):
    # Expansion in (l-e)^k, log|l-e|; returns linear operation on endpoint fp constants.
    @lru_cache(None)
    def terms(i,k,d):
        if k==0 and d==0:return {i:F(1)}
        if d>2:return {}
        R=defaultdict(F)
        for (j,c),n in mat[i].items():
            if e==c:
                for a,v in terms(j,k,d if k else d-1).items():add(R,a,n*v/(k if k else d))
            elif k:
                for h in range(k):
                    t=n*(-1)**h/(e-c)**(h+1)/k
                    for a,v in terms(j,k-1-h,d).items():add(R,a,v*t)
        if k:
            for a,v in terms(i,k,d+1).items():add(R,a,-v*(d+1)/k)
        return R
    return terms(i,k,0)
def dprime(key,mat):
    out=defaultdict(int)
    typ,i,b=key
    if typ=='E':
        for j,f,n in mat[i]:dlog(out,('E',j,b),lead(f,2,b),n)
    else:
        for e in (0,1):dlog(out,('E',i,e),e-b,2*e-1)
        for j,f,n in mat[i]:
            a=f.diff(2)
            if a:
                c=-f.at(2,0)/a
                dlog(out,('I',j,b),a,n)
                dlog(out,('I',j,b),b-c,n)
                dlog(out,('I',j,c),b-c,-n)
            else:dlog(out,('I',j,b),f,n)
    return {key:n for key,n in out.items() if n}
def outer_matrix(tabs,mat,vec):
    W=list(dict.fromkeys(chain(*tabs)))
    d={}
    for key in W:
        d[key]=dprime(key,mat)
        for j,h in d[key]:
            if j not in W:W.append(j)
    def wt(key):
        return {0:0,2:1,3:2}[len(vec[key[1]])]+(key[0]=='I')
    W.sort(key=wt)
    rows=[[(W.index(j),h,int(n)) for (j,h),n in d[key].items()] for key in W]
    for i,row in enumerate(rows):assert all(j<i for j,h,n in row)
    return W,rows
def dump_mat(rows):
    return [[[j,h.dump(),n] for j,h,n in row] for row in rows]
def get_mat(rows):
    return [[(j,F.load(h),n) for j,h,n in row] for row in rows]
def generate_stack():
    A=combine(load());V,M=angular_matrix(A)
    print('ANG',len(V),sum(map(len,M)))
    mat=rho_basis(M)
    tabs=[reduce_rho(d,V,mat) for d in A]
    W,N=outer_matrix(tabs,M,V)
    print('RHO',len(W),sum(map(len,N)),[len(t) for t in tabs])
    for f in sorted({f for row in N for j,f,n in row},key=str):print('LETTER',f)
    stack=dict(V=[([k[0]]+[f.dump() for f in k[1:]] if k else []) for k in V],M=dump_mat(M),
               W=[[h,i,rat(b).dump()] for h,i,b in W],N=dump_mat(N),
               tabs=[[[W.index(key),v.dump()] for key,v in tab.items()] for tab in tabs])
    STACK.write_text(json.dumps(stack,separators=(',',':'))+'\n')
def read_stack():
    if not STACK.exists():generate_stack()
    data=json.loads(STACK.read_text())
    V=[tuple([k[0]]+[F.load(f) for f in k[1:]]) if k else () for k in data['V']]
    W=[(h,i,F.load(b) if h=='I' else int(F.load(b)==1)) for h,i,b in data['W']]
    tabs=[{k:F.load(v) for k,v in t} for t in data['tabs']]
    return V,get_mat(data['M']),W,get_mat(data['N']),tabs
if __name__=='__main__':generate_stack()
