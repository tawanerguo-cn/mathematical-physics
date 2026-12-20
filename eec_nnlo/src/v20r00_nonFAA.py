"""Six complete colors for k=ell=0 while group 70 is being assembled."""
from v20r00_sum import merge,results,json,s,groups,defaultdict
from v20kernel import colors

def selected():
    table=merge()
    exact=merge(-1,True)
    tail=json.loads((results/'v20rnags00_nonFAA.json').read_text(encoding='utf8'))
    N,E=list(groups())[70]
    assert (N,E)==(tuple(tail['N']),tuple(tail['E']))
    assert [g for g,*_ in groups()[N,E]]==tail['ids']
    assert tail['limit']==0 and all(t[0]!='FAA'for t in tail['terms'])
    data=table['terms'][:]
    if table['missing_groups']:
        assert table['missing_groups']==[70]
        assert table['covered_rays']+len(tail['ids'])==965
        data.extend(tail['terms'])
    acc=defaultdict(int)
    for c,n,l,j,w in data:
        if c!='FAA':acc[c,n,l,j]+=s.sympify(w)
    terms=[[*k,str(s.expand(v))]for k,v in sorted(acc.items())if s.expand(v)]
    cols=[c for c in colors if c!='FAA']
    assert set(cols)==set(t[0]for t in terms)
    assert all(l==0 and n in (-1,0) and -4<=j<=0 for c,n,l,j,w in terms)
    neg=defaultdict(int)
    for sign,rows in ((1,terms),(-1,exact['terms'])):
        for c,n,l,j,w in rows:
            if c!='FAA' and n<0:neg[c,n,l,j]+=sign*s.sympify(w)
    assert not any(s.expand(w)for w in neg.values())
    out=dict(scope=table['scope']+' Six colors only. All FAA coefficients omitted.',
             columns=table['columns'],through_n=0,covered_rays=965,total_rays=965,colors=cols,
             complete=False,complete_for_listed_colors=True,missing_colors=['FAA'],terms=terms)
    dest=results/'v20r00_nonFAA.json'
    dest.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('six colors',len(terms),'zero negative-power differences')
if __name__=='__main__':selected()
