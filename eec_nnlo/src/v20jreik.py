"""One-scale internal lines with one or both linear denominators 11 and 15."""
from v20jpent_eik import *
from v20rvjet_scalar import get

FAMILIES = ((0,3,11), (0,3,15), (0,3,11,15), (0,1,3,11),
            (0,1,3,15), (0,1,3,11,15))
COLORS = ('FFF','FFA','FAA')

def neg(x):
    return tuple(-k for k in x)

def minus(x,y):
    return add(x,neg(y))

def unit(n,j):
    return tuple(int(i==j) for i in range(n))

# Coefficients q_i in the denominators 1 - q_i z and their differences.
@lru_cache(None)
def support(top):
    r,y,x,t,Y,v = map(ej,range(6))
    if top==15:
        return (X0,t,x), {(0,1):r,(0,2):v,(1,2):y}, (2,-1,0)
    assert top==11
    return (X0,minus(x,t)), {(0,1):minus(y,t)}, (1,0)

@lru_cache(None)
def euler(top,ex):
    """Integral I(ex) with kernel (1-z)^(2b)(1-tz)^(-b), or (1-z)^b."""
    q,diff,d=support(top)
    def delta(i,j):
        return (1,diff[i,j]) if i<j else (-1,diff[j,i])
    basis={(X0,0):R(1)}
    inds=[i for i,k in enumerate(ex) if k>0]
    if len(inds)>=2:
        i,j=inds[:2]
        sg,ds=delta(i,j)
        v=euler(top,minus(ex,unit(len(q),j)))
        w=euler(top,minus(ex,unit(len(q),i)))
        return sumx(shiftx(v,minus(q[i],ds),sg),shiftx(w,minus(q[j],ds),-sg))
    if not inds:
        for j in range(1,len(q)):
            if ex[j]:
                a=add(ex,unit(len(q),j))
                c=minus(a,unit(len(q),0))
                return sumx(shiftx(euler(top,a),diff[0,j]),shiftx(euler(top,c),q[j]))
        h=-ex[0]
        terms=[basis]
        for k in range(1,len(q)):
            if not d[k]:continue
            v=euler(top,add(ex,unit(len(q),k)))
            terms.append(shiftx(v,diff[0,k],b*d[k]))
        return shiftx(sumx(*terms),k=1/(h+1+sum(d)*b))
    i,=inds
    for j,p in enumerate(ex):
        if p<0:
            sg,ds=delta(i,j)
            a0=add(ex,unit(len(q),j))
            a1=minus(a0,unit(len(q),i))
            return sumx(shiftx(euler(top,a0),minus(ds,q[i]),sg),
                        shiftx(euler(top,a1),minus(q[j],q[i])))
    n=ex[i]
    if n==1:
        if i:
            return {(neg(q[i]),i):-1/b}
        return {(X0,k):R(w)/(b*d[0]) for k,w in enumerate((1,*d[1:])) if w}
    terms=[shiftx(basis,k=-1)]
    for k,c in enumerate(d):
        if i!=k and c:
            w=add(minus(ex,unit(len(q),i)),unit(len(q),k))
            terms.append(shiftx(euler(top,w),q[k],c*b))
    return shiftx(sumx(*terms),neg(q[i]),1/(n-1-b*d[i]))

@lru_cache(None)
def simple(top,A,nu,k):
    """Return gamma, regular part and monomials for a single Lambda^(-k)."""
    L=1+nu[0]-A
    n=1+nu[-1]-A
    m=1+nu[1] if len(nu)==3 else 0
    D=L+m+n-k
    args=((A,-1),(L,1),(n,1))+(((m,0),) if m else ())
    scale,G=gamma(args,((k,0),(D,2)))
    row=[]
    for h in range(k):
        e=(1-D-h,n,m) if top==15 else (1-D+n-h,m)
        row.append(shiftx(euler(top,e),k=sign(h)*comb(k-1,h)))
    u=ej(3,-k) if top==11 else X0
    return G,shiftx(sumx(*row),u,scale)

@lru_cache(None)
def loop(M,A,nu,eta):
    """Separate Lambda_15 = Lambda_11 + r, retaining all powers."""
    j=tuple(i for i in M if i>=8)
    assert len(eta)==len(j) and len(M)==len(eta)+len(nu)
    powers=dict(zip(j,[1+i for i in eta]))
    U,V=powers.get(11,0),powers.get(15,0)
    result=[]
    for top,order,other in ((11,U,V),(15,V,U)):
        if not order:continue
        tabs=[]
        for p in range(order):
            if p and not other:continue
            c=(comb(other+p-1,p) if p else 1)*sign(p if top==11 else U)
            G,T=simple(top,A,nu,order-p)
            tabs.append(shiftx(T,ej(0,-other-p),c))
        result.append((top,G,sumx(*tabs)))
    return result

def source_rows(colors=COLORS):
    for color,M,raw,P in get(colors):
        if M not in FAMILIES:continue
        core,k,X,Z,A,nu,eta=raw
        ns=(core[0]-A,*core[1:])
        assert sum(ns)==k-2
        ex=(*X[::-1],*(-i for i in Z[::-1]))
        yield (color,M),ns,ex,A,nu,eta,scalar(P)

def addsource(tables,j,key,ns,ex,g,val,parts):
    pref,H=norm()
    meas=tuple(int(j!=d)for d in (2,1,0))+(0,0,0)
    ex=add(ex,meas)
    angular_r,G=angular(j,g,ns)
    for top,Z,loop_r in parts:
        d=3 if top==15 else 2
        reg0=combine(H,G,Z)
        T=tables[top][key]
        for (px,i),u in angular_r.items():
            base=add(ex,px)
            c0=val*pref*u
            for (pl,k),w in loop_r.items():
                put(T,(mapx(add(base,pl)),i*d+k,reg0),c0*w)

def rawtables(j,colors=COLORS):
    out={k:defaultdict(dict)for k in [11,15]}
    for key,ns,ex,A,nu,eta,val in source_rows(colors):
        addsource(out,j,key,ns,ex,0,val,loop(key[1],A,nu,eta))
    for top in out:
        for key,T in out[top].items():
            out[top][key]={k:v for k,v in T.items() if v}
    return out

if __name__=='__main__':
    for j in range(3):
        now=time.time()
        tables=rawtables(j,COLORS+('FAf',))
        for top,rows0 in tables.items():
            print(j,top,'elapsed',time.time()-now,'rows',sum(map(len,rows0.values())),
                  'min',min(v.val()for T in rows0.values()for v in T.values()),flush=True)
