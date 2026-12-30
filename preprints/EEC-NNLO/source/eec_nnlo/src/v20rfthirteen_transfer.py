"""Two independent leaves 03,12. Transfer the 12 Schwinger weight first."""
import json,sys
from collections import defaultdict
from functools import lru_cache
from math import comb
from itertools import product
from v20rfthirteen_mv import (evaluate,setup,beam,sy,Mat,zero,clean,plus,rank,
     cases,results,emit,valdict,terminal,close,gamma_ratio,mul,strong,fragments,W)
from v20rfthirteen import degree
from v20rfbeam_core import angular as kernel
from v20rfthirteen_tri import b,h,one
from v20rayform import Set

def moments(i,j):
    """The two factors are D02-D12 and D23-D12."""
    if i+j>2:
        from v20rfthirteen_tzero import factors
        assert i+j==3
        for l,t,G in factors(i,j):
            yield l,t,{(y,x,r,e,d,k):c for (x,y,r,d,e,k),c in G.items()}
        return
    term=beam.term
    A=beam.plus(term(1,1),term(-1,0),term(1,2,3),term(-1,2,4))
    B=beam.plus(term(1,0,3),term(-1,0),term(1,1,4),term(-1,2,4))
    F=[(A,term())]*i+[(B,term(1,4))]*j
    assert len(F)<=2
    for bits in product((0,1),repeat=len(F)):
        count=sum(bits)
        yield 0,count,beam.times(*(r[k]for k,r in zip(bits,F)))
    if i+j==2:
        dot=(beam.times(term(2),term(1,4))if j==2 else
             term(2)if i==2 else beam.plus(term(),term(1,4),term(-1,3)))
        yield 1,0,dot
@lru_cache(None)
def contractions(i,j):return tuple(moments(i,j))
def pieces(key,data):
    I,p,J=key
    assert I==(13,15) and p==(1,2)
    T=defaultdict(zero);R=defaultdict(list)
    for c,G in data.items():
        for k,X,D,w,idx in G:
            i,d,e,f,j=D
            assert d in (-1,-2) and e==-1 and f>=0
            x,y,r,s=X
            H=5-degree(I,J,X)
            g=r+1-i-j
            assert g>=0
            for a in range(i+1):
                for z in range(j+1):
                    if a+z:
                        coef=(-1)**(a+z+1)*comb(i,a)*comb(j,z)
                        R[c].append((k,X,(i-a,d,a+z-1,f,j-z),w*coef,idx))
            for l,t,V in contractions(i,j):
                # Divide one b here, for the additional logarithmic ray.
                pref=w*b**k*(1-b if not l else one)/h
                for q in range(g+1):
                    m=t+q
                    v0=7+x+y+s-len(I)+m
                    tag=(c,3+y-len(I),v0,r-l-m,-J.count(13),H,2+y,m)
                    for (dx,dy,ds,dd,de,dk),z in V.items():
                        T[tag,(x+2+dx,y+3+m+dy,s+1+ds,0,0,0),dd+d,f+de,2-l-dk]+=z*pref*comb(g,q)
    Y=defaultdict(zero)
    for (tag,ex,d,e,k),v in clean(T).items():
        for (l,vec),z in kernel(d,e,k):Y[tag,l,plus(ex,vec)]+=z*v
    return clean(Y),R

def transfer(key,data,show=True):
    I,p,J=key
    if len(p)==3 or p==(0,1) or (set(J)=={6} and all(X[3]+1>=D[3]+D[4] and X[0]>=-2
                 for G in data.values()for k,X,D,w,idx in G)):
        from v20rfthirteen_tzero import solve
        return solve(key,data,show)
    ch=next((j for j in J if j in (6,7,14)),0)
    if ch in (6,7):ch+=100
    jac,axes,layers,C,Z=setup(ch,(),(0,1),True)
    T,R=pieces(key,data)
    @lru_cache(None)
    def monomial(ex):
        return tuple(p+sum(t*z for t,z in zip(ex,vals))for p,vals in zip(jac,zip(*axes)))
    out=defaultdict(zero)
    for ((idx,m,a,e,i,H,p0,p1),l,ex),coef in T.items():
        assert l in (0,1)
        if ch==106:assert ex[3]==0
        for (q,k,ap,z,t,chi),w in W(H,m,J.count(ch%100)).items():
            u=monomial((*ex,a,e,z-1-m,k+i,ap,t,chi,0,p0,p1))
            out[u,2*q+l]+=coef*w
    A={}
    for (u,i),w in clean(out).items():
        if u not in A:A[u]=Mat(7,6 if ch else 4)
        assert w.prec>=7
        for k in range(7):A[u][k,i]=w[k]
    v0=Set(layers[0].D).lookup[layers[0].x0]
    assert all(u[v0]>=0 for u in A)
    total=defaultdict(int)
    for L in layers:
        if not A:break
        if show:print('shift',L.j,L.n,len(A),flush=True)
        if L.j!=2:A=strong(A,L,7,1,False,4)
        else:
            V=terminal(A,L)
            if V:
                value=close(L,C,Z,V,show=show)
                for i,z in enumerate(mul(value,gamma_ratio((-2,),(1,)))):total[i-6]+=8*z
    if R:
        P=evaluate((I,(1,),J),R,show)
        for j,z in P.items():total[int(j)]+=sy.sympify(z)
    return valdict({i:sy.expand(z)for i,z in total.items()})

def run(ids,primitive=False):
    path=results/'v20rfthirteen_rows.json'
    table=json.loads(path.read_text('utf8'))
    pending={i:t for i,t in enumerate(cases())if i in ids}
    for i in ids:
        key,data=pending[i]
        check=i in (209,35,153,68)or (primitive and i in (157,227))
        if check:data={0:data[0]}
        print('start',i,key,flush=True)
        bank=results/(f'v20rfthirteen_parts_{i}.json'if i!=87 else 'v20rfthirteen_tzero_87.json')
        if primitive:bank=results/f'v20rfthirteen_primitive_{i}.json'
        if primitive=='chain':bank=results/f'v20rfthirteen_chain_{i}.json'
        if primitive=='moving':bank=results/f'v20rfthirteen_moving_{i}.json'
        parts=json.loads(bank.read_text('utf8'))if bank.exists()else {}
        dep=rank(data)
        V={c:defaultdict(int)for c in data if c not in dep}
        split=len(set(key[-1]))>1 and primitive!='chain'
        for sub,T in (fragments(key,data)if split else [(key,data)]):
            from v20rfthirteen_fan import audit_group
            info=audit_group(sub,T)
            assert 'resonance'not in info,info
            for c in sorted(V,key=lambda k:len(T[k])):
                name=str((sub[-1],c))
                if name not in parts or check or i==206:
                    if primitive=='moving':
                        from v20rfthirteen_moving import solve
                        parts[name]=solve(sub,{c:T[c]})
                    elif primitive=='chain':
                        from v20rfthirteen_chain import solve
                        parts[name]=solve(sub,{c:T[c]})
                    elif primitive:
                        from v20rfthirteen_primitive import solve
                        parts[name]=solve(sub,{c:T[c]})
                    else:parts[name]=transfer(sub,{c:T[c]})
                    emit(bank,parts)
                for j,z in parts[name].items():V[c][int(j)]+=sy.sympify(z)
                print('done',i,name,flush=True)
        for c,weights in dep.items():
            V[c]={j:sum(sy.Rational(str(w))*V[q][j]for q,w in weights.items())for j in range(-6,1)}
        B={str(c):valdict({j:sy.expand(z)for j,z in v.items()})for c,v in V.items()}
        if str(i)in table:
            for c,t in B.items():
                ref=table[str(i)]['b'][c]
                for j in ref.keys()|t.keys():
                    d=sy.expand(sy.sympify(ref.get(j,'0'))-sy.sympify(t.get(j,'0')))
                    assert not d,(i,c,j,d)
            print('equality',i,B.keys(),flush=True)
        else:
            assert not check
            method='chain primitive'if primitive=='chain'else 'leaf primitive'if primitive else 'leaf transfer'
            if primitive=='moving':method='moving chain'
            table[str(i)]=dict(I=key[0],p=key[1],J=key[2],count={c:len(Y)for c,Y in data.items()},
                id=next(iter(data.values()))[0][-1],b=B,method=method,table=bank.name)
            emit(path,table)
if __name__=='__main__':run(list(map(int,sys.argv[1:]))or [209,35,153,68,86,97,62,90,157,227,147,218,121,137,113,129])
