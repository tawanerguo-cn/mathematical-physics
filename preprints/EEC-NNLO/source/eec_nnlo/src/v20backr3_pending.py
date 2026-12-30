"""Partial central sum. This does not impute the missing mixed pentagon."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_eval import *
from v20backr3_form import dest,geo
from v20backr3_mixed import fname,mixpath
from hashlib import sha256

completed=(6,7,8,12,16,17,18,19,20,21,22)
def Ctable():
    Z=defaultdict(int)
    own=sumup(completed)
    for c,n,j,v in own:Z[colors.index(c),n,j]+=sp.sympify(v)
    idx=set(completed)
    for name in ('C','Cx'):
        doc=read(results/f'v20backm2_{name}.json')
        assert not idx.intersection(doc['indices'])and doc['stop']==0
        idx.update(doc['indices'])
        for c,n,j,v in doc['terms']:Z[c,n,j]+=sp.sympify(v)
    assert sorted(idx)==[j for j in range(23)if j!=11]
    return Z

def combine():
    Y=defaultdict(int);H=defaultdict(int);top=defaultdict(int)
    C=Ctable()
    for k,v in C.items():H[k]-=v
    for suf in ('','_odd'):
        doc=read(results/f'v20backm2_D{suf}.json')
        assert doc['n_lanes']==759
        for c,n,l,j,v in doc['terms']:
            if l==-2:top[c,n,j]+=sp.sympify(v)
            if suf and l==-1 and j<0:H[c,n,j+1]+=sp.sympify(v)
            if not suf and l==-2 and n==-1 and j<=-2:Y[c,0,j+2]-=sp.sympify(v)
    assert not any(sp.expand(v)for v in top.values())
    for (c,n,j),v in H.items():
        Y[c,n,j]+=v
        if n==-1:
            Y[c,0,j]+=2*v
            if j<0:Y[c,0,j+1]+=3*v
    def rows(T):
        return [[colors[c],n,j,str(sp.expand(v))]for (c,n,j),v in sorted(T.items())if sp.expand(v)]
    # Only the three colours absent from G11 can be called complete here.
    clean={3,5,6}
    mix=[mixpath((),4),mixpath((0,),0),results/'v20backm2_dp/pent_2_4_2.json']
    info=[dict(file=str(p.relative_to(results)),sha256=sha256(p.read_bytes()).hexdigest(),stop=read(p)['stop'])for p in mix]
    base=list(plan().values());G=centers()
    return dict(status='partial: the mixed central pentagon G11 is excluded',
        fields=['color','n','b','coefficient'],stop=0,
        families=len(base),rays=sum(map(len,base)),centers=sum(len(T)for _,T in G),
        done_centers=sum(len(T)for i,(_,T)in enumerate(G)if i!=11),
        complete_colors=[colors[i]for i in sorted(clean)],
        G11=dict(chain=G[11][0],lanes=len(G[11][1]),checkpoints_excluded=info),
        C_without_G11=rows(C),H_log1_without_G11=rows(H),E_log1_without_G11=rows(Y),
        E_log1_complete_colors=rows({k:v for k,v in Y.items()if k[0]in clean}))
if __name__=='__main__':
    d=combine()
    print('n=0 b^-2', [r for r in d['E_log1_without_G11']if r[1:3]==[0,-2]])
    print(d['families'],d['rays'],d['centers'],d['done_centers'],len(geo()))
    write(results/'v20backr3_pending.json',d)
