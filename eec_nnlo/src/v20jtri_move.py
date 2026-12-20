"""Extra external lines 6,7. Pair 02,12 is brought to 03,13 by exchanging the two spectators."""
from v20jtri_main import *
from v20ray import projector
from v20jtri_sparse import compact_first,compact_last
from math import comb
def incoming():
    a=list(main_raw(ids=(125,)))
    d=list(main_raw(pair=(0,2),ids=(117,118,119,120)))
    assert len(a)+len(d)==957
    return a+d
def switch():
    match=defaultdict(Q)
    out=defaultdict(Q)
    for (c,idx),n,J,j,(x,y,e,r),D,w in incoming():
        assert n==2
        def emit(channel,u,sign=1):
            out[channel,(c,idx if idx!=125 else 119),j,(x+u,y,e,r),D]+=sign*w
        if idx in (119,125):
            er=e-int(idx==119)
            match[c,j,(x,y,er,r),D]+=w*(1 if idx==119 else -1)
            if idx==125:emit(6,0)
        elif idx==118:emit(6,-1);emit(7,-1,-1)
        elif idx==120:emit(7,0)
        else:assert idx==117;emit(6,0)
    assert not any(match.values())
    return {k:[(idx,2,(k,),j,X,D,w)for (ch,idx,j,X,D),w in out.items()if k==ch and w] for k in (6,7)}
def move_system(which):
    M=1 if which==6 else 0
    L=s.Matrix([[0,0,0],[-1,-2,0],[3,6,0]])
    Z=s.Matrix([[0,0,0],[1,-6,0],[1,-6,0]])
    W=s.Matrix([[0,0,0],[0,0,0],[0,0,-8]])
    U=s.Matrix([[0,0,0],[0,0,0],[-1,6,2]])
    K=s.Matrix([[0,0,0],[0,0,0],[4,0,0]])
    V=(6*s.eye(3)+L,s.eye(3)+(1-M)*W,Z,M*W)
    H=[s.zeros(3)for i in range(6)]
    H[1]=s.Matrix([[0,0,0],[0,-8,0],[1,-6,-2]])
    H[2 if M else 4]+=U
    if M:H[3]+=W+K
    P=push(V,H,letter)
    old=beam.conn()[0]
    B=beam.conn()[1]
    # Restore all six individual angular letters.
    Ts=[s.zeros(4)for i in range(6)]
    Ts[2],Ts[0],Ts[5],Ts[3]=old
    Ts[1]=B[0][:4,:4]-old[3]
    Ts[4]=B[1][:4,:4]-old[1]
    W=[s.kronecker_product(s.eye(12),l)+s.kronecker_product(p,s.eye(4))for l,p in zip(Ts,P)]
    R=[W[i]for i in (2,0,5,3)]
    A=push(R,[W[1],W[4],s.zeros(48)],lambda i,j:delta(0,i,j))
    return V,P,R,A
def fmat(M):return Mat([[int(v)for v in a]for a in M.tolist()])
def inspect():
    print('records',[(k,len(v))for k,v in switch().items()],flush=True)
    for ch in (6,7):
        V,P,R,A=move_system(ch)
        print(ch,'v',V,'r',[(m.rank(),m.rows)for m in R],flush=True)
        for j in [0,1]:
            Y,D,k=projector(fmat(A[j]));print('null',j,k,Y.rank(),flush=True)

@lru_cache(None)
def U(d):
    if d==0:return {(0,0):one/8,(1,0):one/4}
    out=defaultdict(zero)
    for (q,m),c in U(d-1).items():out[q,m-1]+=c*(6*b+d-1)
    out[0,-1]-=b
    out[0,0]+=b
    return clean({k:v/(d+8*b)for k,v in out.items()})
@lru_cache(None)
def wm(m):
    # b int B q^(4-m) (1-Qq)^m/(1-Aq) dq, Q=1-z. Outside z^(-m-1).
    assert 0<=m<=3
    out=defaultdict(zero)
    for j in range(m+1):
        d=4-m+j
        c=one*comb(m,j)*(-1)**j
        for i in range(1,d+1):
            for (v,t),u in U(i).items():out[v,t+j,-1-d+i]-=u*c
        out[2,j,-1-d]-=c/4
    return clean(out)
def shifted(tab,channel):
    out=defaultdict(zero)
    for ((idx,m,a,e,i,j),l,ex),coef in angles(tab).items():
        for (q,n,z),c in wm(m).items():
            x,y,r,f,g,h0=ex;t=-1-m
            if channel==6:j0=z;e0=e
            else:j0=0;e0=e+z
            out[idx,l,q,(a+t,e0,n,j0),(x,y+t+n,r,f+j0,g,h0)]+=coef*c*(-1)**((e0+n+j0)%2)
    return clean(out)
def build_move(channel):
    V,P,R,A=move_system(channel)
    source=switch()[channel]
    tab=angular(source)
    x=reduce_v(shifted(tab,channel),V)
    print('v',channel,len(tab),len(x),flush=True)
    mid=compact_first(x,R)
    print('mid',len(mid),flush=True)
    end=compact_last(mid,A)
    print('final',len(end),flush=True)
    assert all(v.prec>=8 and v[0]==0 for v in end.values())
    rows=[[i,j,l,[str(v[k])for k in range(1,8)]]for (i,j,l),v in sorted(end.items())]
    print('delta',sum(j==3 for i,j,l,v in rows),flush=True)
    save(rows,'move'+str(channel)+'_rows')
    return rows
def solve_move(channel,rows):
    V,P,R,A=move_system(channel)
    D=boundary(V,P,R,A)
    print('boundary',flush=True)
    Z=transport(A,D)
    terms=contract(Z,[(tuple(i),j,l,v)for i,j,l,v in rows])
    result=[[i,j,v]for (i,j),v in sorted(terms.items())]
    print(result[:1],flush=True)
    save(result,'move'+str(channel))
    return terms
if __name__=='__main__':
    import sys
    for c in (6,7):
        r=build_move(c) if '--reuse'not in sys.argv else json.loads((results/f'v20jtri_move{c}_rows.json').read_text())
        solve_move(c,r)
