"""Compress every single-soft term into 12 reflected four-particle observables."""
from collections import defaultdict
from v20np5fa_single import routes,flow
from v20np5fa_kernels import save
# direct count, adjacent direct, angular rate in direct, live cap count,
# live adjacent, cap normal rate, transverse rate, endpoint normal, endpoint
# transverse and endpoint log coefficient.
TABLE={
    'qq':(2,1,-2,3,1,3,-2,0,0,0),
    'qg':(1,0,3,3,1,3,5,10,7,4),
    'gq':(1,1,3,3,2,3,4,10,7,4),
    'gg':(2,1,6,3,2,3,5,16,12,4)}
def collect():
    groups=defaultdict(lambda:[0]*10)
    counts=defaultdict(int)
    for c,bit in routes():
        hard,l,u,axis,cx,cy=flow(c,bit)
        m,n,k,i,j,t=map(int,c[:6]);p=int(c[9])
        obs=sorted([m,n,k,hard])
        M,N,K,H,L,R=[obs.index(i)for i in [m,n,k,hard,l,u]]
        if (M,N,K)>(3-N,3-M,3-K):
            M,N,K,H,L,R=3-N,3-M,3-K,3-H,3-L,3-R
        key=(M,N,K,H,L,R)
        v=groups[key]
        counts[key]+=1
        if axis==3:
            v[0]+=p;v[1]+=p*(t>0);v[2]+=int(c[13]+c[14])*p
        for use,a,d,live,eta in ((cx and int(c[10])&4,int(c[13]),int(c[14]),axis==2,False),
                                 (cy and int(c[10])&8,int(c[14]),int(c[13]),axis==1,t in(3,5))):
            if not use:continue
            if live:
                assert not eta
                v[3]+=p;v[4]+=p*(t>0);v[5]+=a*p;v[6]+=d*p
            else:
                v[7]+=a*p;v[8]+=d*p;v[9]+=a*p*eta
    rows=[]
    for key,w in sorted(groups.items()):
        M,N,K,H,L,R=key
        kind=''.join('q'if t in(0,3)else'g'for t in (H,L))
        norm=2
        assert [norm*x for x in TABLE[kind]]==w,(key,kind,w,TABLE[kind])
        rows.append(dict(legs=key,reflection=norm,kind=kind,counts=counts[key],weights=w))
    assert len(rows)==12 and sum(counts.values())==110
    return rows
if __name__=='__main__':save('compact',dict(table=TABLE,rows=collect()))
