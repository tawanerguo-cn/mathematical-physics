"""q derivative from three straight paths, including b^0 with the deep source files."""
from v20backneg5_high import *
from v20backneg5_der import collect

def cols(v):
    T=s.Poly(s.expand(v),S)
    return [T.nth(i)for i in range(5)]
def divide(T,a,c):
    v=[]
    for x in T:v.append(s.expand((x-(v[-1]*c if v else 0))/s.Integer(a)))
    return v
def init(e,cap):
    q=(e-1)*S
    z=gg((-1+q,1+q),(2*q,))
    A=reg(combine(z,gg((1+S,1+S),(2+2*S,))))
    B=reg(combine(z,gg((1,-1,S,S),(2*S,))))
    Y=[];W=[]
    for n in range(cap+1):
        t=s.zeros(120,1);w=s.zeros(120,1)
        for k in (0,1):
            num=(e-1)*(-1)**k
            soft=divide(divide(cols(A[n]),-1,num),1,1)
            hard=divide(cols(B[n]),1,-num)
            rem=divide(soft,2,1)
            for j in range(5):
                i=24*j+k
                a=3-j
                p=soft[a]if a>=0 else 0
                t[i]=p;t[i+3]=p+hard[a+1]
                t[i+6]=-p;t[i+9]=-p-hard[a+1]
                a=1-j
                p=rem[a]if a>=0 else 0
                v=hard[a+2]if a+2>=0 else 0
                w[i]=p;w[i+3]=p+v
                w[i+6]=-p;w[i+9]=-p-v
        Y.append(t)
        W.append(w)
    return Y,W

def periods_high(e,cap):
    st=monotonic()
    J=connection(e)[-1]
    M=[lift(m,5)for m in J]
    D=list(map(mat,M))
    Y,W=init(e,cap)
    seeds0=[split(v)for v in Y]
    sh=kron(s.Matrix(5,5,lambda i,j:int(i+2==j)),s.eye(24))
    R=invlift(J[1],2)
    print('boundary',e,cap,round(monotonic()-st,2),usage(),flush=True)
    out=[]
    for n in range(cap+1):
        assert (M[0]*W[n]-sh*Y[n]).applyfunc(s.expand).is_zero_matrix
        H=regular(D,seeds0,n)
        end=sum((U*x for U,x in zip(M,H)),Y[n]).applyfunc(s.expand)
        H=[sh*x for x in H]
        H[0]+=W[n]
        H[1]-=R*end
        assert sum((U*x for U,x in zip(M,H)),s.zeros(120,1)).applyfunc(s.expand).is_zero_matrix
        out.append(vert(H).applyfunc(s.expand))
        print('weight',n,round(monotonic()-st,2),usage(),flush=True)
    return out

def period_data(e,cap=5):
    path=results/f'v20backneg5_period{e}.json'
    if not path.exists():
        J=periods_high(e,cap)
        path.write_text(json.dumps([list(map(str,a))for a in J])+'\n',encoding='utf8')
        return J
    return [s.Matrix([s.sympify(v)for v in a])for a in json.loads(path.read_text('utf8'))]

def ray(e,deep):
    K=period_data(e)
    N=norm_series(gg((-1,),()))
    Y=defaultdict(Q)
    @cache
    def mon(i,j,l):
        expr=s.expand(K[j][i]*N[l])
        return [(a,Q(str(c)))for a,c in expr.as_coefficients_dict().items()if c]
    with gzip.open(file5(deep,f't{e}'),'rt',encoding='utf8')as f:
        for line in f:
            i,c,v=json.loads(line)
            assert len(v)<=9 and not any(map(Q,v[:3]))
            for power in (-1,0,1,2,3):
                move=(power+1)*24
                if (i%120)+move>=120:continue
                for a,z in enumerate(v):
                    if z=='0':continue
                    g=Q(z)
                    for b0 in range(9-a):
                        if K[b0][i+move]:
                            for j in range(9-a-b0):
                                for term,co in mon(i+move,b0,j):
                                    Y[c,a+b0+j-8,power,term]+=g*co
    U=defaultdict(lambda:s.S.Zero)
    for (c,a,p,term),val in Y.items():
        if val:U[c,a,p]+=s.Rational(str(val))*term
    U={k:s.expand(v)for k,v in U.items()if v}
    print('direction',e,len(U),flush=True)
    assert all(k[2]<=1 for k in U),[(k,v)for k,v in U.items()if k[2]>1][:6]
    return U

def simpledeep(u):
    count=Counter();out={}
    for tag,d,c,v,l,(a,h),p in read5(u,'ACD',True):
        count[tag,d]+=1
        y=Series(p.coeffs(),prec=7)
        for direct,i,j,rates,kind,slot,G,v0 in factors(tag,d,v,l):
            m,n=(a,h)if direct else(h,a)
            key=(c,tag,i+m,j+n,rates,kind,slot,G)
            out[key]=out.get(key,0)+v0*y
    return count,collect({k:v for k,v in out.items()if v.length()})
def finish(deep):
    R={e:ray(e,deep)for e in (5,-5,3)}
    vals={}
    for key in set().union(*[set(t)for t in R.values()]):
        c,j,d=key
        p,m,h=[R[e].get(key,0)for e in (5,-5,3)]
        if d>=0:
            assert s.expand(4*p-m-3*h)==0,(key,p,m,h)
            q=(p+(-1)**d*m)*s.Rational(5**d,2)
        else:q=(4*p-m-3*h)/16
        q=s.expand(q)
        if q:vals['B',*key]=q
    if deep:
        for u in (1,2):
            count,out=simpledeep(u)
            if u==2:
                for k,v in json.loads(file5(True,'x').with_suffix('.counts').read_text('utf8')):count[tuple(k)]=v
                out.update(vals)
            check(u,'',out)
            save_der(u,count,out,deep=True)
    else:
        data=json.loads((results/'v20backneg5_der2simple.json').read_text('utf8'))
        counts={tuple(k):v for k,v in data['count']}
        for k,v in json.loads(file5(False,'x').with_suffix('.counts').read_text('utf8')):counts[tuple(k)]=v
        vals.update({(k,c,j,d):s.sympify(v)for k,c,j,d,v in data['parts']})
        check(2,'',vals)
        save_der(2,counts,vals)

if __name__=='__main__':
    install(850)
    if '--period'in sys.argv:
        for e in (5,-5,3):period_data(e)
    else:
        deep='--deep'in sys.argv
        prep(deep)
        finish(deep)
