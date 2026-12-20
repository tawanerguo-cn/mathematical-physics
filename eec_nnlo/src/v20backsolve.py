"""Confluent interpolation at physical Mellin poles; all inputs are exact."""
from v20backhigh import *
B=sp.Symbol('b')
Z=sp.zeta
ln=sp.log(2)
z2,z3=Z(2),Z(3)
basis=[1,z2,z3,z2**2,Z(5),z2*z3,z2*ln,ln**4,z2*ln**2,sp.polylog(4,sp.Rational(1,2)),ln,ln**2,ln**3,z3*ln]
@lru_cache(None)
def pole(cut,c,n,d,k):
    p=k-d
    if p < -4:return zero
    assert p<0
    source=read('backpole')['cuts'][cut].get(c,{})
    dic=source.get(str(p),{}).get(str(n),{}).get(str(k),{})
    return sp.expand(sum((ratio(v)*basis[int(i)]for i,v in dic.items()),zero))
def partials(slots,c,n,d,cut,seed):
    """Recover unknown amplitudes at weight d from fixed-angle negative powers.
    Additional independent equations are checked entrywise, including all zero rows."""
    A=sp.Matrix(d,len(slots),lambda k,i:ratio(slots[i][0]**(k-slots[i][1]))/fac(k-slots[i][1])if k>=slots[i][1]else zero)
    r=sp.Matrix([pole(cut,c,n,d,k)-level(seed,c,k)for k in range(d)])
    assert A.rank()==len(slots)
    if slots:
        a=A[:len(slots),:].inv()*r[:len(slots),:]
        for (m,j),v in zip(slots,a):seed[c,m,j]=sp.expand(v)
    for k in range(d):
        assert level(seed,c,k)==pole(cut,c,n,d,k),(cut,c,n,d,k,level(seed,c,k),pole(cut,c,n,d,k))
    return seed

@lru_cache(None)
def gam(xs,n):
    out=[1]
    for i in range(1,n+1):
        out.append(sp.expand(sum((-1)**j*Z(j)*sum(u*x**j for x,u in xs)*out[i-j]for j in range(2,i+1))/sp.Integer(i)))
    return sum(w*B**i for i,w in enumerate(out))
@lru_cache(None)
def rr33(c,n,d):
    a=exact(read('backrad')['coefficients'][c]['lp'if n==-1 else'nlp'])
    g=gam(((1,2),(-2,1),(3,-1)),5-d)
    return (g*a).series(B,0,6-d).removeO().expand().coeff(B,5-d)
@lru_cache(None)
def rr4(c,n,d):
    if d>4:return zero
    g=gam(((-1,2),(3,2),(-3,1),(4,-1)),4-d)
    for i,p,(x,y)in read('backfan_four')['rational']:
        if p==n and COLORS[i]==c and x:
            def rat(v):return sum(ratio(s)*B**i for i,s in enumerate(v))
            return (B**4*g*rat(x)/rat(y)).series(B,0,5-d).removeO().expand().coeff(B,4-d)
    return zero
def known(n,d):
    k='lp'if n==-1 else'nlp'
    R={};V={}
    for c in COLORS:
        R[c,4,0]=rr4(c,n,d)
        if d>=3:R[c,3,3]=rr33(c,n,d)
        if d>=2:
            R[c,3,2]=exact(read('backrad_high_rr')[c][k][5-d])
            for m in (2,3):V[c,m,2]=exact(read('backrad_high_rvtop'+str(m))[c][k][5-d])
        if d>=1:V[c,2,1]=exact(read('backrad_high_rvone')[c][k][5-d])
    for c,p,m,b,s in read('backm4_sum')['terms']:
        if p==n and b==-d:V[c,m,0]=exact(s)
    return R,V
def reconstruct(n,d):
    assert n in (-1,0)and d in (4,5)
    R,V=known(n,d)
    for c in COLORS:
        partials(([(1,0)]if not n else[])+[(3,0),(3,1)],c,n,d,'RR',R)
        partials(([(1,0)]if not n else[])+[(2,0),(3,0),(3,1)],c,n,d,'RV',V)
    return R,V
def consistency(n,d,R,V):
    if d==5:
        a=read_rr()[n]
        assert all(val(R,*i)==val(a,*i)for i in set(R)|set(a))
    for c in COLORS:
        for k in range(d):
            assert pole('UV',c,n,d,k)+pole('VV',c,n,d,k)==T(n,d)[c,k]
            assert T(n,d)[c,k]+level(R,c,k)+level(V,c,k)==0
    return True

@lru_cache(None)
def cuts(n):
    import v20backvv as VV
    u=UV.coefficient(n)
    v=VV.coefficient(n)
    def rd(x):
        return sp.expand(sum((ratio(y)*z for y,z in zip(x,basis)if y),zero))
    return {cut:{(c,b,k):rd(a[b+4,i,k]) for b in range(-4,1)for k in range(6) for i,c in enumerate(COLORS)}
            for cut,a in (('UV',u),('VV',v))}
def virtual(n,d):
    def get(c,v,k):
        a=cuts(n)[v].get((c,k-d,k),zero)
        if k<d:assert a==pole(v,c,n,d,k)
        return a
    X={(c,k):get(c,'UV',k)+get(c,'VV',k)for c in COLORS for k in range(d+1)}
    if d>=4:assert X==T(n,d)
    return X
def r1(c,d):
    a=read('backm1rv_sum')
    assert tuple(a['colors'])==tuple(COLORS) and 2<=d<=5
    return sum((exact(t) for i,k,t in a['terms']if COLORS[i]==c and k==-d),zero)
def solve(n,d,m31=None):
    """b^-d sector. At d=3 m31[c] is the needed coefficient at b^-2 in the RV m3 log term."""
    assert n in (-1,0)and d in (3,4,5)
    R,V=known(n,d)
    for c in COLORS:
        partials(([(1,0)]if not n else[])+[(3,0),(3,1)],c,n,d,'RR',R)
        slots=([(1,0)]if n==0 else[])+[(2,0),(3,0),(3,1)]
        if n==0 and d==3:
            if m31 is None:
                V[c,1,0]=r1(c,d)
                slots.remove((1,0))
            else:
                V[c,3,1]=exact(m31[c])
                slots.remove((3,1))
        partials(slots,c,n,d,'RV',V)
        if n==0:assert V[c,1,0]==r1(c,d)
    X=virtual(n,d)
    for c in COLORS:
        for k in range(d):assert X[c,k]+level(R,c,k)+level(V,c,k)==0
    return R,V,X
def comb(src):
    return sp.expand(sum((q*src[c]for q,c in zip(weights,COLORS)),zero))
def calc(n,d,m31=None):
    R,V,X=solve(n,d,m31)
    if d>=4:assert consistency(n,d,R,V)
    if d==5 and n==-1:assert dict((k,v)for k,v in V.items()if v)==parse(read('backrv_lead')['log'])
    P=makeP({5:[1,2,2,3,3],4:[1,2,3,3],3:[1,2,3]}[d])
    finite={c:sp.expand(X[c,d]+level(R,c,d)+level(V,c,d))for c in COLORS}
    for c in COLORS:
        assert finite[c]==sp.expand(project_T(X,c,P)+project(R,c,P)+project(V,c,P))
        if c=='Fff':assert finite[c]==(exact(read('backff')['coefficients'][str(n)][d])if d<=3 else zero)
        if n==-1:assert finite[c]==exact(read('closed')['colors'][c]['distribution']['back'][d])
    def show(rows):return {c:str(x)for c,x in rows.items()}
    return dict(RR=pack(R),RV=pack(V),RR_finite=show({c:level(R,c,d)for c in COLORS}),
                RV_finite=show({c:level(V,c,d)for c in COLORS}),virtual=show({c:X[c,d]for c in COLORS}),
                physical=show(finite),nf5=str(comb(finite)))
def direct_checks():
    """Compare joint b,delta reconstructions with pole data without using finite values."""
    rr=read_rr()
    v=read('backrv_join')
    assert v['projection1']==v['projection2'] and v['complete'] and not v['missing'] and not v['family_delta']
    next_=read('backrv_next')
    assert next_['complete'] and not next_['failed'] and not next_['family_delta']
    rv={-1:parse(read('backrv_lead')['log']),0:parse(v['projection1']['log_raw'])}
    for k,y in rv[-1].items():rv[0][k]=rv[0].get(k,zero)+2*y
    out={}
    for n in (-1,0):
        R,V,X=solve(n,5)
        assert {h:p for h,p in R.items()if p}=={h:p for h,p in rr[n].items()if p}
        assert {h:p for h,p in V.items()if p}==rv[n]
        for c in COLORS:
            for k in range(5):
                for cut,y in (('RR',rr),('RV',rv)):
                    assert level(y[n],c,k)==pole(cut,c,n,5,k)
        out[str(n)]=dict(RR=pack(rr[n]),RV=pack(rv[n]))
    assert {k:v for k,v in solve(-1,4)[1].items()if v}==parse(next_['log'])
    return out
def main():
    totals=read('backm67_all')['totals']
    assert len(totals)==84 and not any(exact(k[-1])for k in totals)
    assert read('backm5_sum_0')['y']==[]
    assert all(exact(t)==0 for c,n,m,k,t in read('backm4_sum')['terms']if n==-1)
    direct=direct_checks()
    out={}
    for n in (-1,0):
        data={}
        for d in (5,4,3):
            block=calc(n,d)
            print(n,d,block['nf5'],flush=True)
            data[str(d)]=block
        out[str(n)]=data
    candidate=out['0'].pop('3')
    part=read('backr3_pending')
    assert set(part['complete_colors'])=={'FFf','Fff','S'}
    known3={c:zero for c in part['complete_colors']}
    for c,n,k,x in part['E_log1_complete_colors']:
        if n==0 and k==-2:known3[c]=exact(x)
    V3={(c,m,j):exact(v)for c,m,j,v in candidate['RV']}
    assert all(val(V3,c,3,1)==v for c,v in known3.items())
    d3_checked={c:candidate['physical'][c]for c in known3}
    out=dict(scope='Born dz at a^3 with b=-epsilon, y=1-z, L=log(y). Indexed first by n, then d. RR and RV rows [color,m,j,[b^(j-d)]A] in y^(n+m*b) L^j. Negative-power reconstruction uses no finite physical spectrum.',colors=COLORS,weights=list(map(str,weights)),solutions=out,independent_d5=direct,
             nlp_d3_verified_colors=d3_checked,
             conditional_nlp_d3=dict(warning='Only FFf, Fff, S have an independent m3 j1 check. The other four and nf5 depend on unresolved chi=-1/3 and chi=0 soft overlaps. Not a verified physical coefficient.',candidate=candidate))
    (res/'v20backsolve.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
