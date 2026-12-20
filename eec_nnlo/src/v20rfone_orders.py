"""Blockwise K-projection for any nonnegative N on the five no-W masks.
Only positive powers are inserted on new angular edges, so the unshifted supports
suffice to audit every N.  Results for separate colours and sectors are checkpoints.
"""
from v20rfone_data import *
from v20rfour import base_rows,shifts,newton_data,rvalues
from v20input import colors
from v20rfone import dump
import argparse
families={'pair':[()],'contact':[(7,),(7,7)],'triple':[(13,),(13,13)]}
def supported(I,D):
    if I and I[0]==7:return D[4]<0
    return alive(I,D)
def audit():
    from v20rfone_pair import split,ang
    from v20rfone_triple import outer_mono
    seen=defaultdict(set);count=Counter()
    for j,I,J,P in base_rows():
        if I not in masks:continue
        count[I]+=len(P)
        for c,k,X,D,n,d in P:
            if I and I[0]==7:assert not alive(I,D)
            if not supported(I,D):continue
            d0=tuple(min(0,v)for v in D)
            if (J,d0)in seen[I]:continue
            seen[I].add((J,d0))
            if not I:
                ang(d0)
                split(J,(1,1,1,1))
            if I and I[0]==7:
                assert set(J)<={3,7,12,13}
                assert d0[1]==d0[3]==0 and d0[4]==-1
            if I and I[0]==13:
                u,v,e,f,m=d0
                if f==-1:
                    v,u=u,v;e,f=f,e
                    assert set(J)<={5,13,14}
                else:assert 5 not in J
                assert e==-1 and not f and m>=-1 and v>=-2 and not (v<-1 and m<0)
                outer_mono(J)
    report=dict(unshifted_records={str(k):count[k]for k in masks},
        candidate_shapes={str(k):sorted(seen[k])for k in masks},
        note='Clipping positive angular powers to zero; extra t terms only increase powers and outer-mask multiplicities.')
    dump('support',report)
    return report
def iter_rows(N,kind,c):
    idx=0
    for j,I,J,P in base_rows(3-N):
        if I not in families[kind]:continue
        p=[v for v in P if v[0]==c and supported(I,v[3])]
        if not p:continue
        W=newton_data(p)[c]
        for K,U in shifts(N,N+j-3,J):
            Y=[v for v in rvalues({c:W*U}) if supported(I,v[3]) and v[1]<=5]
            if Y:yield idx,I,K,Y
            idx+=1
def checkpoint_name(N,kind,c):
    if N<0:raise ValueError('N>=0')
    if kind not in families or c not in range(len(colors)):raise ValueError((kind,c))
    # NTFS usually folds FFF, FFf and Fff into one path. Preserve published S links.
    label='S' if colors[c]=='S' else f'{c}_{colors[c]}'
    return f'N{N}_{kind}_{label}'
def run(N,kind,c,redo=False):
    name=checkpoint_name(N,kind,c)
    dst=results/f'v20rfone_{name}.json'
    if dst.exists() and not redo:
        data=json.loads(dst.read_text(encoding='utf8'))
        expected=(N,kind,colors[c])
        actual=(data.get('N'),data.get('kind'),data.get('color'))
        if actual!=expected:
            raise ValueError(f'{dst}: expected {expected}, found {actual}')
        return data
    data=iter_rows(N,kind,c)
    if kind=='triple':
        from v20rfone_triple import reduce_save
        from v20rfone_exact import solve
        reduce_save(data,name,False)
        solve(name)
        ans=json.loads((results/f'v20rfone_{name}_triple.json').read_text(encoding='utf8'))['b'][str(c)]
    else:
        if kind=='contact':from v20rfone_contact import evaluate
        else:from v20rfone_pair import evaluate
        ans=list(map(str,evaluate(data)[1][c]))
    V=dict(N=N,kind=kind,color=colors[c],powers=list(range(-5,1)),units='K, spectrum=K/16',b=ans)
    dump(name,V)
    return V
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--N',type=int)
    parser.add_argument('--kind',choices=tuple(families),nargs='+',default=list(families))
    parser.add_argument('--color',choices=colors,nargs='+',default=colors)
    parser.add_argument('--redo',action='store_true')
    a=parser.parse_args()
    if a.audit:print(audit()['unshifted_records'])
    if a.N is not None:
        for c in a.color:
            for k in a.kind:print(run(a.N,k,colors.index(c),a.redo),flush=True)

