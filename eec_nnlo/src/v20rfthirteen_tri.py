"""K-normalized measured-vertex triangles; original 023 and 0123^k sectors.
The two angular poles are assigned to spectator 3 after reflecting the spectators.
"""
from collections import defaultdict,Counter
from math import comb
from itertools import combinations,product
from functools import lru_cache
import time,sys,json
from v20jtri_move import (s,b,h,one,Q,zero,clean,beam,U,setup,move_system,reduce_v,
                           compact_first,compact_last,boundary,transport,contract)
from v20rfthirteen import degree,results,emit,cases,ctx
ctx.cap=14

@lru_cache(None)
def outside(D):
    # Coefficients of products of distances after angular averaging at fixed R^2.
    L=[i for i,d in enumerate(D)for k in range(d)]
    assert min(D)>=0 and len(L)<=3
    term,V,plus,times=beam.term,beam.V,beam.plus,beam.times
    Z=[{} for _ in range(len(L)+1)]
    def push(indices,extra,m):
        for bits in product((0,1),repeat=len(indices)):
            k=sum(bits)+m
            F=[V(L[i])for i,u in zip(indices,bits)if not u]
            Z[k]=plus(Z[k],times(term(1,*([5]*k)),extra,*F))
    push(list(range(len(L))),term(),0)
    for i,j in combinations(range(len(L)),2):
        W=times(term(one/h),plus(V(L[i]),V(L[j]),times(term(-1),beam.dist(L[i],L[j]))))
        push([k for k in range(len(L))if k not in(i,j)],W,1)
    return Z

def records(key,data):
    I,p,J=key
    assert p in ((0,2),(1,3))
    for c,raw in data.items():
        for j,X,D,w,idx in raw:
            if p==(0,2):
                X=(*X[:2],X[3],X[2]);D=(D[1],D[0],D[3],D[2],D[4])
            assert D[1]==D[3]==-1
            yield c,len(I),J,5-degree(I,J,X),j,X,(D[0],D[2],D[4]),w

def angular(source):
    tab=defaultdict(zero)
    for idx,n,J,H,j,(x,y,e,r),D,u in source:
        assert n in (2,3)
        for l,tensor in enumerate(outside(D)):
            assert l<=n
            a=([b,-one,one/h] if n==2 else [b*(1-b),b,-one,one/h])[l]
            c=b**j*u*beam.rising(h,l)*a/h
            # Jacobian v^2, detector/spectator weights v^(5+x+y+r),
            # Gaussian mass v^(-n). Keep the shifted energy degree here too.
            a=7+x+y+r-n
            assert a==2+n+len(J)-e+(H-5)
            tag=(idx,3+y-n,a,e-l,-J.count(13),-J.count(5),H)
            for (w,v,m,d,f,k),z0 in tensor.items():
                tab[tag,x+2+w,y+2+v,r+1+m,0,0,0,d-1,f-1,n-1-k]+=c*z0
    return clean(tab)

def project_ang(T):
    # At n=2,3 and N=1 the one new positive power is S^(b+1).
    # Use the inverse of the one-denominator k=1 recursion to lower it.
    out=defaultdict(zero)
    def step(idx,v,x,y,r,f,g,q,d,e,k):
        if not v.coeffs():return
        def put(i,w,a=0,c=0,t=0,u=0,z=0,p=0):
            out[idx,i,(x+a,y+c,r+t,f+u,g+z,q+p)]+=v*w
        if k==-1:
            assert d==e==-1
            step(idx,v,x+1,y+1,r,f,g,q,-1,-1,0)
            step(idx,v,x+1,y,r+1,f,g,q,0,-1,0)
            step(idx,v,x,y+1,r+1,f,g,q,-1,0,0)
            return
        if d==e==-1:
            if k==0:put(3,1);return
            step(idx,v,x-1,y-1,r,f,g,q,d,e,k-1)
            step(idx,-v,x,y-1,r+1,f,g,q,0,e,k)
            step(idx,-v,x-1,y,r+1,f,g,q,d,0,k)
            return
        if e>0:
            step(idx,v,x,y-1,r-1,f,g,q,d,e-1,k-1)
            step(idx,-v,x+1,y,r-1,f,g,q,d,e-1,k)
            step(idx,-v,x+1,y-1,r,f,g,q,d+1,e-1,k)
            return
        if d>0 and e<0:
            step(idx,v,x-1,y,r-1,f,g,q,d-1,e,k-1)
            step(idx,-v,x,y+1,r-1,f,g,q,d-1,e,k)
            step(idx,-v,x-1,y+1,r,f,g,q,d-1,e+1,k)
            return
        if d>0:
            assert (d,e)==(1,0)
            step(idx,v,x,y,r-1,f,g,q-1,0,0,k-1)
            step(idx,v,x,y+2,r,f,g,q-2,0,0,k)
            step(idx,-v,x+1,y+1,r-1,f,g,q-2,0,0,k)
            return
        if k==0:
            assert (d,e) in ((-1,0),(0,-1))
            put(1 if d==-1 else 2,Q(1,3))
            put(0,Q(1,6))
            return
        assert k in (1,2,3),(k,d,e)
        if d==e==0:
            if k==1:put(0,Q(-1,2),t=-1,p=-1)
            elif k==2:put(0,b/(1-b),-1,-1,-1)
            else:put(0,b*(1-2*b)/((1-b)*(2-b)),-2,-2,-1,p=1)
            return
        assert (d,e) in ((-1,0),(0,-1))
        i=1 if d<0 else 2
        a,c,u,z=(-1,0,-1,0)if e<0 else(0,-1,0,-1)
        if k==1:put(i,1,a,c,0,u,z)
        else:
            step(idx,v*(k-1-3*b)/(k-1-b),x+a,y+c,r,f+u,g+z,q,d,e,k-1)
            step(idx,v,x+a,y+c,r+1,f+u,g+z,q+1,0,0,k)
    for (idx,*K),v in T.items():step(idx,v,*K)
    return clean(out)

@lru_cache(None)
def moment(d,t):
    # b int B q^d/(1-Aq)^t. Keys use basis, Q_0, A, z, 1-A, Q_0-A.
    assert t in (0,1,2)and d>=-int(t==0)
    if not t:return {(q,k,0,0,0,0):w for (q,k),w in U(d+1).items()}
    if not d and t==1:return {(2,0,-1,0,0,0):-one/4}
    T=defaultdict(zero)
    if d:
        for r,c in ((t,1),(t-1,-1)):
            for (q,k,a,z,f,g),w in moment(d-1,r).items():T[q,k,a-1,z,f,g]+=w*c
    else:
        T[0,0,1,1,-1,-1]-=b
        for (q,k,a,z,f,g),w in moment(0,1).items():
            T[q,k,a+1,z,f,g-1]+=w*(6*b)
            T[q,k+1,a,z,f,g-1]-=w*(8*b)
        for (q,k),w in U(1).items():T[q,k+1,0,0,0,-1]+=w*(1+8*b)
    return clean(T)
@lru_cache(None)
def negative(d,t):
    T=defaultdict(zero)
    if t:
        for (q,k,a,z,f,g),w in negative(d,t-1).items():
            T[q,k+1,a,z,f,g-1]+=w
        for (q,k,a,z,f,g),w in moment(d,t).items():
            T[q,k,a+1,z,f,g-1]-=w
    else:
        for (q,k,a,z,f,g),w in moment(d,1).items():
            # A=Q_0 and R=(1-6T)/2.
            assert not(f or g)
            if q==2:
                T[0,k+a,0,z,0,0]+=w/2
                T[1,k+a,0,z,0,0]-=3*w
            else:T[q,k+a,0,z,0,0]+=w
    return clean(T)
@lru_cache(None)
def W(H,m,t):
    T=defaultdict(zero)
    if m<0:
        assert m==-1
        return negative(H-1+t,t)
    for j in range(m+1):
        fac=comb(m,j)*(-1)**j
        for (q,k,a,z,f,g),w in moment(H-2-m+t+j,t).items():
            T[q,k+j,a,z,f,g]+=w*fac
    return clean(T)

def v_terms(table,ch,t):
    out=defaultdict(zero)
    for ((idx,m,a,e,i,j,H),l,ex),coef in table.items():
        x,y,r,f,g,h0=ex
        for (q,k,ap,z,p,chi),w in W(H,m,t).items():
            shift=z-1-m
            v0=a+shift+p+chi
            e0=e+(ap if ch==7 else 0)
            j0=j+(ap if ch==6 else 0)
            r0=r+(chi if ch==6 else 0)
            g0=g+(chi if ch==7 else 0)
            f0=f+j0+(p if ch==6 else 0)
            out[idx,l,q,(v0,e0,k+i,j0),(x,y+shift+k+i,r0,f0,g0,h0)]+=coef*w*(-1)**((e0+k+i+j0)%2)
    return clean(out)

@lru_cache(None)
def system(ch):
    return move_system(ch)if ch else setup()
@lru_cache(None)
def periods_for(ch):
    V,P,R,A=system(ch)
    return transport(A,boundary(V,P,R,A))
def project(source,ch=0,t=0):
    V,P,R,A=system(ch)
    T=angular(source)
    Y=project_ang(T)
    Z=v_terms(Y,ch,t)
    print('triangle sizes',len(T),len(Y),len(Z),flush=True)
    X=reduce_v(Z,V)
    print('v',len(X),flush=True)
    mid=compact_first(X,R)
    end=compact_last(mid,A)
    print('end',len(end),flush=True)
    assert all(v.prec>=7 for v in end.values())
    return [[idx,j,l,[str(v[k])for k in range(7)]]for (idx,j,l),v in sorted(end.items())]
def fragments(key,data):
    I,p,J=key
    if J in ((6,7),(6,7,7)):
        # B7=B6+x_0. Recursive partial fraction, keeping a source key.
        m=J.count(7)
        for h in range(m+1):
            K=(7,)*h if h else (6,)
            shift=m-h+int(bool(h))
            rows={c:[(j,(X[0]-shift,*X[1:]),D,-w if h else w,idx)
                     for j,X,D,w,idx in G]for c,G in data.items()}
            yield (I,p,K),rows
    else:yield key,data
def process(key,data,code):
    dest=results/f'v20rfthirteen_moments_{code}.json'
    cache=json.loads(dest.read_text('utf8'))if dest.exists()else {}
    parts=cache.get('energy_v2',{})
    total=defaultdict(lambda:defaultdict(int))
    for k,T in fragments(key,data):
        I,p,J=k
        if 14 in J:raise NotImplementedError(k)
        ch=next((e for e in J if e in(6,7)),0)
        name=str(J)
        if name not in parts:
            parts[name]=project(records(k,T),ch,len(J)if ch else 0)
            emit(dest,dict(energy_v2=parts))
        vals=contract(periods_for(ch),parts[name])
        for c,V in vals.items():
            for j,z in enumerate(V):total[c][j-6]+=z
    return dict(method='triangle',energy_v2=True,table=dest.name,b={str(c):{str(j):str(s.expand(z))for j,z in total[c].items()if s.expand(z)}for c in data})
def check_homogeneity():
    # Insert Sum(x_i)/Sum(x_i) before the v and w changes. Evaluate the
    # rational prefactors for generic interior x,y,v with formal 1,T,R.
    x,y,v=Q(2,9),Q(1,3),Q(3,5)
    r=1-x-y
    def evaluate(rows,ch,t):
        tab=v_terms(project_ang(angular(rows)),ch,t)
        out=defaultdict(zero)
        for (idx,l,i,ve,xe),w in tab.items():
            vals=(v,v-1,v-1/y,v-1/(1-x),x,y,r,1-x,1-y,x+y)
            for a,n in zip(vals,ve+xe):w*=a**n
            out[idx,l,i]+=w
        return out
    def increment(X,j):
        return tuple(m+int(i==j)for i,m in enumerate(X))
    for ch,t in ((0,0),(6,1),(7,2)):
        J=(ch,)*t
        X=(0,0,0,t-1)
        base=[(0,2,J,5,0,X,D,Q(1))for D in ((0,0,0),(1,0,0),(1,1,0))]
        up=[(idx,n,J,H+1,j,increment(Y,i),D,w)
            for idx,n,J,H,j,Y,D,w in base for i in range(4)]
        A=evaluate(base,ch,t);B=evaluate(up,ch,t)
        for k in set(A)|set(B):
            diff=A[k]-B[k]
            assert not any(diff[j]for j in range(7)),(ch,t,k,diff)
    print('homogeneity insertion matched for no, simple and double moving poles')

def run(select):
    check_homogeneity()
    import traceback
    from v20rfthirteen_children import children,ticket,apply_den
    direct=results/'v20rfthirteen_children.json'
    raw=results/'v20rfthirteen_rows.json'
    req=[]
    for tag,key,data in children('direct'):
        if key[1]==(0,2):
            req.append(('child',ticket(tag,key),direct,key,data))
    for i,(k,T) in enumerate(cases()):
        if k[1]in ((0,2),(1,3))and 14 not in k[2]:req.append((str(i),str(i),raw,k,T))
    for code,t,path,k,data in req:
        if select and code not in select:continue
        rows=json.loads(path.read_text('utf8'))if path.exists()else {}
        if t in rows and rows[t].get('energy_v2'):continue
        print('start',code,k,flush=True)
        try:ans=process(k,data,code)
        except Exception:
            traceback.print_exc()
            continue
        if code=='child':ans=apply_den('direct',ans);ans['tag']='direct'
        else:ans['id']=next(iter(data.values()))[0][-1]
        rows[t]=dict(I=k[0],p=k[1],J=k[2],count={c:len(v)for c,v in data.items()},**ans)
        emit(path,rows)
        print('ok',code,flush=True)
if __name__=='__main__':run(sys.argv[1:])
