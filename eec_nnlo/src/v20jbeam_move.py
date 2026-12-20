"""The extra (0,1,2) chart after exchanging measured legs. J=9 is a moving s pole."""
from v20jbeam_color2 import *

# Variables are t,1-t,Y-t,Y,1-Y. Every power of g=(t-Y)/(1-Y)
# maps to a monomial with sign. The point w=g needs only W_g0,W_g2.
@lru_cache(None)
def sdiv(n):
    # s^n/(s-g) times (s-w)^b(1-s)^6b. Keys i,w-power,g-power.
    if n==0:return {(2,0,0):one}
    out=defaultdict(zero)
    if n>0:
        for (i,l),v in C(n-1).items():out[i,l,0]+=v
        for (i,l,r),v in sdiv(n-1).items():out[i,l,r+1]+=v
    else:
        for (i,l),v in C(n).items():out[i,l,-1]-=v
        for (i,l,r),v in sdiv(n+1).items():out[i,l,r-1]+=v
    return clean(out)

@lru_cache(None)
def sfull(n,j,l):
    out=defaultdict(zero)
    # s-arm weights, flag d=1 for the extra denominator w-g.
    for k in range(l+1):
        f=comb(l,k)*(-1)**k
        if j==0:
            for (i,a),v in sc(n+k).items():out[i,a,0,1]+=f*v
            for (i,a,p),v in sdiv(n+k).items():out[i,a,p,1]-=f*v
        else:
            for r in range(j):
                h=f*comb(j-1,r)*(-1)**(j-1-r)
                for (i,a,p),v in sdiv(n+k+r).items():out[i,a+j-1-r,p,0]+=h*v
    return clean(out)

def addw(out,W,c=1,pg=0):
    for (i,a,d),v in W.items():out[i,a,d+pg]+=v*c

@lru_cache(None)
def wm(i,n):
    if i<2:return {(j,a,0):v for (j,a),v in wint(n)[i].items()}
    if n==-1:return {(5,0,0):one}
    a=n+1
    out=defaultdict(zero)
    if n>=0:
        k=b/(a+2*b)
        addw(out,wm(0,n),k)
        addw(out,wd(2,a-1),-k,1)
        addw(out,wd(0,a-1),k,1)
    else:
        k=b/(a+b)
        addw(out,wd(2,a),-k)
        addw(out,wd(0,a),k)
    out[4,a,0]-=k
    return clean(out)

@lru_cache(None)
def wd(i,n):
    if n==0:return {((6,8,7)[i],0,0):one}
    out=defaultdict(zero)
    if n>0:
        addw(out,wm(i,n-1))
        addw(out,wd(i,n-1),1,1)
    else:
        addw(out,wm(i,n),-1,-1)
        addw(out,wd(i,n+1),1,-1)
    return clean(out)

@lru_cache(None)
def wfull(args):
    n,j,l,wp,tp,lp,yp=args
    out=defaultdict(zero)
    for (i,w,g,d),v in sfull(n,j,l).items():
        for (k,p,r),u in (wd if d else wm)(i,w+wp).items():
            # (1-g)=(1-t)/(1-Y)
            out[k,p+tp,lp+1,yp+r+g,-1-r-g]+=v*u*(-1)**((r+g)%2)
    out=clean(out)
    assert all(k<8 for k,*_ in out)
    return out

def moving():
    # t^b S0, t^b S1, W00, W01, t^b Sg, W0g, Wg0, Wgg
    # all scaled by t^-b (1-t)^(-7b).
    e=s.eye(8)
    L=[s.zeros(8) for _ in range(5)]
    pp,rr=tconn()
    L[0][:4,:4]=pp;L[1][:4,:4]=rr
    def put(i,row,powers):
        for k,n in enumerate(powers):
            if n:L[k][i,:]+=row*n
    lg=(0,0,1,0,-1)
    l1=(0,1,0,0,-1)
    lt=(0,1,0,1,-1)
    put(4,e[4,:]-e[0,:],lt)
    put(4,6*e[4,:]+e[0,:],l1)
    put(4,-7*e[4,:],(0,1))
    put(5,e[5,:]-e[7,:]-e[2,:]+e[6,:],lg)
    put(5,6*e[5,:]+e[2,:],l1)
    put(5,-e[4,:],(1,))
    put(6,e[6,:]-e[2,:],lg)
    put(6,7*e[6,:]+e[0,:]+e[2,:],l1)
    put(6,-e[0,:],lt)
    put(7,e[7,:]-e[5,:],lg)
    put(7,6*e[7,:]+e[6,:],l1)
    put(7,-e[4,:],lt)
    for i in (5,6,7):put(i,e[i,:],(-1,-7))
    L[2]+=2*e;L[3]-=2*e
    return L

def push(L):
    A,B,C,H,J=L
    Z=s.zeros(8)
    return H.row_join(Z).col_join(B.row_join(H+A+C)),(J+C).row_join(-C).col_join((-B).row_join(J+B)),s.zeros(16)

def coupled(K):
    R,A=conn()
    return [s.kronecker_product(s.eye(16),a)+s.kronecker_product(m,s.eye(16))for a,m in zip(A,K)]

def initial(F):
    C=makeC(final_system())
    Z=s.zeros(64,1)
    Q=[]
    for i,T in enumerate(C):
        row=[]
        for v in T:
            h=s.Matrix.vstack(v[:64,0],Z,v[64:,0],Z)
            assert ((F[1]-(5+2*i)*s.eye(256))*h).applyfunc(s.expand).is_zero_matrix
            row.append(h)
        Q.append(row)
    return Q
def movedrows(test=False):
    src=[]
    for c,idx,I,p,J,records in source(p0=(0,2) if test else (0,1,2)):
        if test and J!=(9,):continue
        assert I==(7,15) and J==(9,) and idx==72
        for n,(x,y,r,e),(d,f,g,h0,k),z,_ in records:
            src.append((n,(y,x,r,e),(g,h0,d,f,k),z,(c,idx)))
    return {((7,15),(0,2,3),(10,)):src}

def intermediates(V):
    A=compile3(V);B=angles(A);T=reduce_both(B,first_only=True)
    print('first stage',len(A),len(B),len(T),flush=True)
    W=defaultdict(zero)
    for ((idx,*arg),i,(x,y,z)),u in T.items():
        for (k,p,r,g,h0),v in wfull(tuple(arg)).items():
            W[idx,i,x,y+h0,z,(k,p,r,g)]+=u*v
    W=clean(W)
    print('after s,w',len(W),flush=True)
    project=tperiods(moving()[:3])
    Y=defaultdict(zero)
    for (idx,i,x,y,z,key),v in W.items():
        for (j,r,t),w in project(*key).items():Y[idx,j*16+i,(x+r,y+t,z)]+=w*v
    Y=clean(Y)
    print('after t',len(Y),Counter(i//16 for idx,i,k in Y),flush=True)
    assert not any(i>=256 and any(v[j]for j in range(9))for (idx,i,k),v in Y.items())
    return {k:w for k,w in Y.items()if k[1]<256}

def make_rows(reuse=False,test=False):
    F=coupled(push(moving()))
    path=results/('v20jbeam_move_check_rows.json' if test else 'v20jbeam_move_rows.json')
    if reuse:
        t={(tuple(idx),j,k):list(map(Q,x))for idx,j,k,x in json.loads(path.read_text(encoding='utf8'))}
    else:
        t=reduce_y(intermediates(movedrows(test)),F,1)
        path.write_text(json.dumps([[*k,list(map(str,v))]for k,v in sorted(t.items())],separators=(',',':'))+'\n',encoding='utf8')
    print('Y',len(t),flush=True)
    print('degree1',[(k,v[0])for k,v in t.items()if v[0]][:80],flush=True)
    return t
if __name__=='__main__':
    import sys
    make_rows('--reuse' in sys.argv,'--check' in sys.argv)
