"""Check flatness over Q(k,z) by the coefficients of each independent
dlog k polynomial in the t residues, allowing the exact U2=-r U1 relation."""
from v20fourw_gauss import get,parts,parse,Q,Mat,root,json,Counter,defaultdict
def flat(j):
    d=get(j);n=len(d['names']);r=2 if j==1 else 1
    M={s:Mat(n,n)for s in d['letters']}
    for a,b,s,v in d['angular']:M[s][a,b]+=Q(v)
    base=defaultdict(lambda:Mat(n,n))
    for a,b,s,v in d['base']:base[s][a,b]+=Q(v)
    count=nonempty=0
    for a,U in M.items():
        ca={s:X for s,X in base.items()}
        for p,V in M.items():
            if p==a:continue
            for s,q in parts((parse(a)-parse(p)).reduce()).items():
                ca[s]=ca.get(s,Mat(n,n))+V*q
        for s,W in ca.items():
            count+=1
            E=U*W-W*U
            if E==Mat(n,n):continue
            nonempty+=1
            for i in range(n):
                E[i,0]-=r*E[i,1];E[i,1]=0
            assert E==Mat(n,n),(a,s,E.rank())
    # Independent constants at w=0. The absence of the zero eigenmode
    # is an algebraic statement; no numerical beta expansion is required.
    s=2 if j==5 else 1
    def row(i,v=1):
        z=Mat(1,9)
        z[0,i]=Q(v)
        return z
    U={1:row(0),2:row(0,-r),**{l:row(l-2)for l in range(3,9)}}
    V={f'U{i}':w for i,w in U.items()if i<=6}
    V['Y6_0']=U[1]+row(7,Q(r-1,r));V['Y6_1']=row(7,Q(r+1,r))
    V['Y10_0']=-U[2];V['Y10_2']=row(8,-2)
    for h in (2,3,6):V[f'Y6_{h}']=U[h]-V['Y6_0']
    for h in (1,4,5):V[f'Y10_{h}']=U[h]-U[2]
    for a,b,c,d0 in ((7,7,1,(1,2,3,4)),(11,8,-1,(1,2,5,6))):
        V[f'Y{a}_0']=c*U[b]
        for h in d0:V[f'Y{a}_{h}']=U[h]-U[b]
    Z=Mat([V[name].entries()for name in d['names']])
    for i,e in enumerate([s]*7+[s+r,s+1]):
        w=Mat([[Z[k,i]]for k in range(n)])
        assert M['1']*w==w*e
    return dict(mark=j,commutators=count,using_U_relation=nonempty,
                boundary_modes=[s]*7+[s+r,s+1])
if __name__=='__main__':
    result=[flat(j)for j in (0,5,1)]
    print(result)
    (root/'results/v20fourw_flat.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf-8')
