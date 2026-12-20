"""Arbitrary Taylor order of the true three-edge and four-edge cycles."""
from v20rfour import *
from v20rfring import *
from v20rayaudit import audit
from v20jetr import getset,reduce1,deg,split
from v20connection import initial,flags
from v20jfull_box import scalar
from v20rffin import gam
from math import comb
P4=(0,1,2,3)
P3=((0,3,4),(1,2,4))
def source():
    for j,I,J,rows in base_rows():
        if 15 not in I:continue
        for c,l,X,D,num,den in rows:
            p=tuple(i for i,q in enumerate(D)if q<0)
            if p not in P3 and p!=P4:continue
            assert all(D[i]==-1 for i in p)
            yield j,I,p,J,c,l,tuple(X),tuple(D),Q(num,den)

def rectangle_symbols():
    """Symmetric residue in W modulo the four inverse edges, before Taylor shifting."""
    cc=Ctx.get(('x','y','r','s','b'))
    x,y,r,s,b=cc.gens();unit=cc.constant(1)
    P=defaultdict(lambda:defaultdict(Q))
    for j,I,J,U in base_rows(2):
     if not I or I[0]!=15:continue
     for c,k,X,D,n,d in U:
        if tuple(D[:4])!=(-1,)*4:continue
        m=D[-1]
        for l in range(min(m+1,len(I))):
            v=(X[0]+m-l+5,X[1]+m-l+5,X[2]+7-m,X[3]+7-m,k)
            P[j,I,J,l,c][v]+=(-1)**(m-l)*comb(m,l)*Q(n,d)
    out=[]
    core=(b**4-2*b**3-b**2+8*b+6)/2
    for (j,I,J,l,c),R in sorted(P.items()):
     assert c in (0,1,2)
     H=cc.constant(0);B=unit
     for a,X in enumerate([(x,y,r,s),(y,x,r,s),(x,y,s,r),(y,x,s,r)]):
        d=prod((sum(X[k]for k in range(4)if q>>k&1)for q in J),start=unit)
        A=cc.from_dict({((v[1],v[0])if a&1 else v[:2])+((v[3],v[2])if a&2 else v[2:4])+(v[4],):h for v,h in R.items()if h})
        H=H*d+B*A;B*=d
     Q0,T=divmod(H,4*B*(x*y*r*s)**5)
     p=(b*b-1 if j==3 and len(I)==1 else core if l else 0)
     assert not T and Q0==(x+y+r+s)*p*(1,Q(-3,2),Q(1,2))[c]
     out.append(dict(j=j,I=I,J=J,c=c,index=l,coefficient=str(Q0)))
    assert len(out)==12
    return out


def timesM(N,c=0,which=None):
    """Positive-ray integrand of the irreducible rectangle only.
    c=0,1,2. which=1,2 splits the original denominator multiplicity.
    """
    if N<0:raise ValueError(N)
    D,E,order=scalar()
    x,y,p,q,u,v,t,z,a,*_=ring().gens()
    A=a*(1+z);T=1+p+q;U=1+u+v;S=A*T+p+(1+z)*q
    K=Set(D)
    X=K.product([(x,1),(1+x,-1),(T,-1),(A*T,1),(S,-1)])
    Y=K.product([(1+x,-1),(U,-1),(A*T,1),(S,-1)])
    P=Poly([])
    if which in (None,1):P+=Poly([-1,0,1])
    if which in (None,2):P+=Poly([3,4,Q(-1,2),-1,Q(1,2)])
    P*=(1,Q(-3,2),Q(1,2))[c]
    b=Poly([N+1,3])
    C=[Poly([1])]
    for i in range(N):C.append(C[-1]*(b-i)*Q(1,i+1))
    W=defaultdict(Poly)
    for i in range(N+1):
        f,k=mul(power(X,i),power(Y,N-i))
        for h,V in E.items():
            W[tuple(u+v for u,v in zip(h,k))]+=V*P*C[i]*C[N-i]*f
    return D,{k:q for k,q in W.items()if q},order

def letter_plan(D,order):
    K=getset([pp(k)for k in D])
    row=[]
    for h,j in enumerate(order):
        A=sorted(f for f in K if deg(f)[j])
        assert all(deg(k)[j]==1 for k in A)
        assert all(c>0 for k in A for a,c in k)
        V=flags([split(f,j)for f in A],order[h+1:])
        for t in V:
            for k,c in t:assert c==1 or (h==len(order)-1 and c==Q(1,2)),(h,k,c)
        row.append(dict(axis=j,forms=[str(pp(f))for f in A],endpoints=[[str(c)for k,c in t]for t in V]))
        K=reduce1(K,j)
    assert not K
    return row

def rectangle():
    D,E,o=scalar()
    L=letter_plan(D,o)
    X=[(v,n)for v,s,n in audit(D,E,o,False)if not s]
    assert all(n>0 for v,n in X)
    projected=[]
    from v20rfbox import timesS
    for N in (0,1,2,4,8,16,32,64):
        _,A,_=timesM(N)
        if N==1:
            h=Poly([2,3])*Poly([2,4,Q(1,2),-1,Q(1,2)])
            assert A=={k:p*h for k,p in timesS(D,E).items()}
        H=[(v,n)for v,s,n in audit(D,A,o,False)if not s]
        assert min(n for v,n in H)>0
        projected.append((N,len(A),min(n for v,n in H)))
    return dict(residues=rectangle_symbols(),letters=L,zero_slopes=X,tests=projected)


def supports():
    counts=Counter();ranges={}
    for j,I,p,J,c,l,X,D,value in source():
        k=(I,p,J)
        counts[k]+=1
        a=ranges.setdefault(k,dict(j=set(),xs=[],div=[]))
        a['j'].add(j)
        if len(p)==4:
            assert D[4]>=0 and j>=2 and J in ((5,),())
            continue
        I,T,U=turn(k,[(l,X,D,value,0)])
        _,X,D,_,_=U[0]
        assert D[0]==D[3]==D[4]==-1 and min(D[1],D[2])>=0
        gaps=(X[2]+2-D[2],X[3]+2-D[1])
        assert min(gaps)>=0
        a['xs'].append(gaps)
        if T in ((5,),(10,)):
            mark=(0,2)if T==(5,)else (1,3)
            A=5+sum(X[i]for i in mark)-len(I)-1
            a['div'].append(A)
        elif 13 in I:assert T in ((),(13,))
        else:assert T in ((),(3,),(12,),(13,),(12,13))
    rows=[]
    for (I,p,J),n in sorted(counts.items()):
        a=ranges[I,p,J]
        data=initial(I,p,J)
        o=[1,2,3]+([4]if 13 in I else [])+[i+7 for i in p]
        R=audit(data,{(0,)*len(data):1},o,False)
        flat=[tuple(v)for v,s,h in R if s==0]
        q=len(o)-3
        expected=[(0,0,0)+tuple(int(i==j)for i in range(q))for j in range(q)]
        expected.append((0,0,0)+(-1,)*q)
        assert set(flat)==set(expected),(I,p,J,flat)
        rows.append(dict(I=I,edges=p,J=J,rows=n,j=sorted(a['j']),
            gaps=list(map(min,zip(*a['xs']))),euler=sorted(set(a['div'])),
            original_axes=o,rays=len(R),zero_slopes=flat))
    assert len(rows)==13,len(rows)
    return rows

def flat(C):
    """Only genuine zero-slope candidates after energy integration by parts."""
    D=C.D
    ix=list(C.active)
    def value(r,p):return min(sum(e[j]*k for j,k in zip(ix,r))for e,c in p)
    (m,coef),=C.beta.D.items()
    assert not coef-1
    data=audit(D,{(0,)*len(D):1},ix,False)
    rows=[]
    for r,t,w in data:
        if t:continue
        e=r[ix.index(3)]+sum(z*value(r,k)for k,z in zip(C.K.keys,m))
        if not e:
            assert sum(map(abs,r))==1 and 1 in r
            j=ix[r.index(1)]
            if type(C)==TCycle:assert j==4
            else:assert j in (6,8)
        rows.append((r,e))
    return len(data),rows


def profiles():
    rows=[]
    for I,J in [((13,15),()),((13,15),(13,)),((15,),()),((15,),(3,)),((15,),(12,)),((15,),(13,))]:
        for sec in ((0,1)if J in ((3,),(12,))else (None,)):
            C=TCycle(I,J,1)if 13 in I else Square(I,J,sec,False,1)
            D=C.D;o=choose_order(C,D);n,Z=flat(C)
            L=letter_plan(D,o)
            # The chart of the analytic-regulator correction.
            A,_=surface(C,D,{})
            u=(2,6,4,0,7,8)if type(C)==TCycle else order0(A,tuple(i for i in C.active if i!=3))
            face=letter_plan(A,u)
            rows.append(dict(I=I,J=J,sector=sec,axes=C.active,order=o,rays=n,flat=Z,steps=L,face_steps=face))
    return rows
def save():
    ctx.cap=15
    A=supports()
    print('supports',len(A),sum(q['rows']for q in A),[(q['I'],q['J'],q['euler'])for q in A if q['euler']],flush=True)
    profile=profiles();R=rectangle()
    out=dict(scope='Any N, RR m=3. Original W-positive paths and rectangle. Descendants use v20rfglobal and v20rfone.',
              rows=sum(q['rows']for q in A),inputs=A,cycles=profile,box=R)
    (results/'v20rfcycleall.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('chart orders',len(profile),'scalar symbols',len(R['residues']))
    return out
if __name__=='__main__':save()
