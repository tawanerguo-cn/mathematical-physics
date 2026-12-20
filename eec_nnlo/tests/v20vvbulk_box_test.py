"""Polynomial cancellation and common-denominator identities for the raw FFf color."""
from v20vvbulk_box import *
def audit():
    ids=defaultdict(list);terms=defaultdict(Q)
    for i,(c,e,M,tt)in enumerate(load(files['RVq'])['rows']):
        k=tuple((s^t).bit_count()for s,t in zip(M,M[1:]))
        k=min(k,k[::-1])
        if k not in family or c not in ('FFf','FAf') or len(components(e,M))>1:continue
        M=tuple(M)
        ids[k,c].append(i)
        h,rev=assignments(M,k)[0]
        inv=mapped(h)
        for t in tt:
            v,d,u,E=unpack(t)
            p=tuple((u[j]if j<6 else 0)-e.count(masks[j])for j in h)
            a=(E[0],*(E[1+j]for j in inv))
            terms[k,c,rev,p,a,d]+=v
    keys={k:{(rev,p,a,d):v for (l,c,rev,p,a,d),v in terms.items()if l==k and c=='FFf'and v}for k in family}
    assert not keys[(1,1,1)] and not keys[(1,1,1,1)]
    other={(rev,p,a,d):v for (k,c,rev,p,a,d),v in terms.items()if k==kind and c=='FAf' and v}
    assert keys[kind] and keys[kind]=={z:-2*v for z,v in other.items()}
    atlas_terms=readatlas(kind);raw_ids,data=source()
    expanded=homogeneous3(data)
    assert expanded==readcube(kind)
    assert raw_ids==ids[kind,'FFf']
    points=[([2,3,5,7,11,13],[1,2,3,4]),([1,3,5,4,2,7],[4,5,3,7])]
    table=[]
    for u,x in points:
        s=[Q(i,sum(u))for i in u]
        a=[Q(i,sum(x))for i in x]
        e=[sum(s[i]for i in mass(m))for m in masks]
        F,vals=integrand(kind,atlas_terms,e,a)
        direct=sum(v*prod(y**i for y,i in zip(a,t))*prod(y**i for y,i in zip(e,p))
                   for (c,m,t,p),v in expanded.items())/F**2
        assert direct==vals['FFf']==-2*vals['FAf']
        table.append(dict(e=u,a=x,F=str(F),coeffs=list(map(str,direct.coeffs()))))
    partition=json.loads((root/'results/v20vvbulk_partition.json').read_text(encoding='utf-8'))
    count={g:v.get('FFf',0)for g,v in partition['group_counts'].items()}
    assert sum(count.values())==39
    assert sorted(i for (k,c),rows in ids.items()if c=='FFf' for i in rows)==sorted(
        i for g,v in partition['rows'].items()if g.endswith('_missing')for src,i,c,k in v if c=='FFf')
    return dict(source='RVq',source_rows={str(key):x for key,x in ids.items()},
                color_count=count,FFf_pair_count=234,FFf_unexpanded_nonzero={name(k):len(v)for k,v in keys.items()},
                factor_FAf_over_FFf='-1/2 for 112 or 211 only',same_polynomial=True,tests=table)
if __name__=='__main__':
    result=audit()
    print(result['FFf_unexpanded_nonzero'])
    (root/'results/v20vvbulk_box_test.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
