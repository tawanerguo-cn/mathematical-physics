"""Compare the unchanged leading rows with the earlier LP triangle input and reduced FFF projection."""
from v20r11tri import *
from v20rmv_scalar import get
from v20r11tri_stage import middle
from v20r11tri_last import last
from v20r11tri_sum import contract
from v20rvjet_scalar import get as previous
from v20jrrot import read_reduced


def check():
    A={}
    for c,M,r,key,q in get(chains=CHAINS):
        if r:continue
        A[c,M,key]=q
    D=Poly([4,2])
    B={}
    for c,M,key,q in previous():
        if M in CHAINS:
            B[c,M,key]=q(D)
    assert A==B,(len(A),len(B),list(set(A)^set(B))[:3])
    print('leading rows',len(A),flush=True)
    c='FFF';j=0
    rows=defaultdict(Poly)
    for (color,M,(m,k,W,Z,a,nu,eta)),q in A.items():
        if c!=color:continue
        if M[1]==1:m,W,Z,nu=m[::-1],W[::-1],Z[::-1],nu[::-1]
        for det,idx in oriented(j,m,W,Z):
            assert det==j
            rows[(M,a,nu,eta),idx]+=q
    E=IEuler(j)
    T={}
    for X in raw(j,rows.items()):
        before=lp.first(E,X)
        now=first_stream(E,X)
        assert set(before)==set(now)
        assert all(v.coeffs()==before[k].coeffs()for k,v in now.items())
        for k,v in now.items():lp.addterm(T,k,v)
    R=last(E,middle(E,T))
    target=results/f'v20jrrot_{c}_{j}.json'
    L=read_reduced(target)
    same=all(k in L and L[k].coeffs()==v.coeffs()for k,v in R.items())and set(L)==set(R)
    print('LP',len(R),len(L),same,flush=True)
    Y=[[i,G,list(map(str,v.coeffs()))]for (k,i,G),v in R.items()]
    Z=json.loads(target.read_text(encoding='utf8'))
    V=contract([('now',Y),('previous',Z)],j)
    assert V['now']==V['previous']
    rec=dict(leading_rows=len(A),projection=[c,j],same_rational_rows=same,
             old_rows=len(L),new_rows=len(R),equal_powers=list(range(-6,1)))
    (results/'v20r11tri_lp_check.json').write_text(json.dumps(rec,indent=1)+'\n',encoding='utf8')


if __name__=='__main__':check()
