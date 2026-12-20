"""Check the partial archive and the extra degree-five overlap terms."""
from v20rfguard import guard
if __name__=='__main__':guard(810)
from v20backr2 import *
from v20backr2_faces import readone,output
from v20backr2_center import split0,angular0,res0
from v20backr2_extra import more
import v20backr2_corner as C
import hashlib

def extra_audit():
    hist=Counter(x[-2]for i,j,c,Y in more()for x in Y)
    save=C.readface
    try:
        C.readface=lambda u,k:readone(u,k,True)if output(u,k,True).exists()else ()
        C.central_rows.cache_clear()
        C.setz(0,0,0)
        assert not any(C.full_edges().values()) and not any(C.corners().values())
        T=C.compress()
        for (c,k,*raw),w in T.items():
            assert not w.truncate(5)
            t=split0(*raw)
            x=sum(res0(angular0(*key)).get(0,0)*v for key,v in t.items())
            assert not sp.expand(x)
        return dict(high=sum(hist.values()),by_degree=sorted(hist.items()),center=len(T),net_through_finite=0)
    finally:
        C.readface=save;C.central_rows.cache_clear()

def archive():
    out={};miss=[];done=[];rows=0
    for g,(kind,N)in enumerate(groups()):
        f=result(f'bulk_{g:03d}')
        if not f.exists():
            miss.append([g,kind,list(N)]);continue
        K=json.loads(f.read_text())
        assert K['kind']==kind and tuple(K['N'])==N and K['i']==g
        for c,n,tag,o,terms in K['entries']:
            assert c in range(7)and n in(-1,0)and (kind=='D'or o)
            assert all(j<=0 for j,v in terms)
            rows+=len(terms)
        done.append([g,kind,len(N),len(K['entries']),hashlib.sha256(f.read_bytes()).hexdigest()])
    out.update(scope='Bare RV m=2. Iterated finite-part bulk plus separate overlap. Incomplete while missing is nonempty.',
               done=len(done),denominator=len(groups()),missing=miss,series_entries=rows,
               original_families=len(axes()),source_files=sum(path(i).is_file()for i in axes()),
               rays=sum(len(g)for g in axes().values()),orders=regularization(),high_source=extra_audit())
    out['higher_log_mismatches']=check(convert(edges()))
    assert not out['higher_log_mismatches']
    print(out,flush=True)
    out['groups']=done
    result('archive').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':archive()
