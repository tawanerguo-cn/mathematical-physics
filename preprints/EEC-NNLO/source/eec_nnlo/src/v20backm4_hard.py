"""Hard-loop RV m=4 region with a single boosted spectator.
The residual direct angular convolution leaves an x=a/(1+a) integral.
Both endpoints retain their dimensional powers in the partial fractions.
"""
from v20backm4_soft import *
if __name__=='__main__':guard(900)
from math import comb
from functools import cache

def mass(mask):
    # Divide the leading chord by 1+a; z=x, y=1-x.
    return {9:'y',11:'y',12:'x',14:'x',13:'u',15:'u'}[mask]

@cache
def parts(N):
    H=tuple((i,j,mass(N[i]^N[j]))for i,j in combinations(range(len(N)),2)if qB.get(N[i]^N[j])==-1)
    if len(H)==1:return 'single',H[0]
    if len(H)==2:
        pivot,=set(H[0][:2])&set(H[1][:2])
        rest={k:next(t for t in (i,j)if t!=pivot)for i,j,k in H}
        light,=set(rest)-{'u'}
        return 'star',(pivot,rest['u'],rest[light],light)
    assert H==((0,2,'y'),(0,3,'u'),(1,3,'x'))
    return 'box',()

@cache
def moment(L,A):
    # x^(r-1) with r=L+A*b.
    assert A
    return R(L)+A*b

@cache
def shifted_beta(l,m,kind):
    s,t=((-2,4),(-1,4),(-2,5))[kind]
    return poch(l,s)*poch(m,t)/poch(l+m,s+t)

@cache
def integrate_linear(L,Y,A,kappa,k,p):
    # Integral of x^(L-1-2b)(1-x)^(Y-1+4b)
    # times integral dv v^k(1-v)^p [(1-kappa)+kappa*v]^(-A+b).
    out=defaultdict(R)
    for j in range(p+1):
        l=k+j
        f=R((-1)**j*comb(p,j))
        for t in range(l+1):
            c=f*((-1)**(l-t)*comb(l,t))/moment(t+1-A,1)
            if kappa=='x':
                i=L-l-1
                m=Y+l-t
                assert m>0
                out[0]+=c*shifted_beta(i,m,0)
                d=Y+l+1-A
                out[2]-=c*shifted_beta(i,d,2)
            else:
                assert kappa=='y'
                h=Y-l-1
                out[0]+=c*shifted_beta(L+l-t,h,0)
                out[1]-=c*shifted_beta(L+l+1-A,h,1)
    return {j:t for j,t in out.items()if t}

@cache
def hard(N,v,A,L,Y):
    typ,info=parts(N)
    u=tuple(a+1 for a in v)
    base=poch(A,-1)/poch(sum(u)-2*A,2)
    assert Y>0
    out=defaultdict(R)
    if typ=='single':
        i,j,k=info
        base*=poch(u[i]-A,1)*poch(u[j]-A,1)*prod(fac(v[l])for l in range(len(N))if l not in (i,j))
        if k=='u':out[0]=base*shifted_beta(L,Y,0)
        elif k=='x':out[1]=base*shifted_beta(L-A,Y,1)
        else:out[2]=base*shifted_beta(L,Y-A,2)
    elif typ=='star':
        i,j,k,r=info
        base*=poch(u[i]-A,1)*poch(u[j]+u[k]-A,1)*prod(fac(v[l])for l in range(len(N))if l not in(i,j,k))
        for h,w in integrate_linear(L,Y,A,'y'if r=='x'else'x',v[j],v[k]).items():out[h]=base*w
    else:
        base*=poch(u[0]+u[1]-A,1)*poch(u[2]+u[3]-A,1)
        # F/(lambda*(1-lambda))=(1-x)p+xq. Euler derivative in p,q.
        for i in range(v[1]+1):
            for j in range(v[2]+1):
                p=v[0]+i;q=v[3]+j
                z=base*((-1)**(i+j)*comb(v[1],i)*comb(v[2],j))/moment(2+p+q-A,1)
                for a,e in (('x',q),('y',p)):
                    for h,w in integrate_linear(L,Y,A,a,e,0).items():out[h]+=w*z
    return tuple((k,w)for k,w in out.items()if w)

@cache
def angle(d,s,t):
    # t=q+1-d. D convolution followed by the q beta.
    return poch(1-d,1)*poch(0,-3)*poch(d,3)*poch(t,-2)*poch(s-t,2)/(fac(d-1)*poch(1,4)*poch(1-d,-2)*fac(s-1))

def processB(row,rows):
    i,r,j,c,p,E,N,edge,g=row
    assert c<0 and g==0
    N=tuple(N);z=defaultdict(R)
    for (col,k,A,m,v0),w in rows.items():
        assert not k
        if not w:continue
        d=E.count(10)-m[4];s=E.count(7)
        if d<=0 or s<=0:continue
        L=1+m[3]+m[5]-E.count(6)-E.count(12)-E.count(14)-d
        t=1+m[1]-E.count(5)-d
        Y=3+E.count(13)+s-t+A-L
        ang=angle(d,s,t)*w
        for key,u in hard(N,v0,A,L,Y):z[col,key]+=ang*u
    return {k:q for k,q in z.items()if q}

def runB():
    out=[]
    for i in sorted(set(i for i,r,j,c,p,e,N,k,g in matched()if c<0)):
        for row,rows in read(i):
            if row[3]>=0:continue
            z=processB(row,rows)
            out.append([row,[[c,h,encode(t)]for (c,h),t in sorted(z.items())]])
            print(i,len(rows),len(z),min((q.val()for q in z.values()),default=999),flush=True)
    assert len(out)==49
    filename('B.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':runB()
