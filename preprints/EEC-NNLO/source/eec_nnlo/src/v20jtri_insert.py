"""Insert X_J/X_J into non-moving groups, exercise both moving-pole connections."""
from v20jtri_move import *
def duplicate(channel):
    source=[]
    for idx,n,J,j,X,D,w in main_raw(ids=(111,)):
        for k in ((1,3)if channel==6 else (0,1,3)):
            x=list(X);x[k]+=1
            source.append((idx,2,(channel,),j,tuple(x),D,w))
    return source

def shifted_all(tab,channel):
    # For m=-1 an extra (1-Qq)^(-1) occurs. Split off
    # (Q-A)^(-1)=1/(v*r) or 1/[v*(1-y)].
    main={k:w for k,w in tab.items()if k[0][1]>=0}
    extra={k:w for k,w in tab.items()if k[0][1]<0}
    out=defaultdict(zero,shifted(main,channel))
    for ((idx,m,a,e,i,j),l,ex),coef in angles(extra).items():
        assert m==-1
        x,y,r,f,g,h0=ex
        r-=int(channel==6)
        g-=int(channel==7)
        for (t,n,z),w in wm(0).items():
            # q^5/(1-Qq)/(1-Aq)=q^4*[1/(1-Qq)-1/(1-Aq)]/(Q-A).
            for q,c in ([(0,one/2),(1,-3*one)]if t==2 else [(t,one)]):
                k=n+z
                out[idx,l,q,(a-1,e,k,0),(x,y+k,r,f,g,h0)]+=coef*c*w*(-1)**((e+k)%2)
            j0=z if channel==6 else 0
            e0=e+z-j0
            out[idx,l,t,(a-1,e0,n,j0),(x,y+n,r,f+j0,g,h0)]-=coef*w*(-1)**((e0+n+j0)%2)
    return clean(out)
def solve(channel):
    V,P,R,A=move_system(channel)
    rows=duplicate(channel)
    x=reduce_v(shifted_all(angular(rows),channel),V)
    print('v',len(x),flush=True)
    mid=compact_first(x,R);end=compact_last(mid,A)
    rows=[[idx,j,l,[str(v[k])for k in range(1,8)]]for (idx,j,l),v in sorted(end.items())]
    assert all(v.prec>=8 and not v[0]for v in end.values())
    Z=transport(A,boundary(V,P,R,A))
    moved=contract(Z,rows)
    ref=json.loads((results/'v20jtri_main.json').read_text(encoding='utf8'))
    original={(i,j):list(map(s.sympify,v))for i,j,v in ref['by_group_b']if j==111}
    diff=[[i,j,[s.expand(x-y)for x,y in zip(v,moved[i,j])]]for (i,j),v in original.items()]
    print(channel,diff,flush=True)
    assert not any(any(row)for i,j,row in diff)
    return diff
if __name__=='__main__':
    d={str(ch):solve(ch)for ch in (6,7)}
    save(d,'insert')
